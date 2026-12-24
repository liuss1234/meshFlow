"""Geometry import and stable face fingerprints.

STEP is imported through SMESH/OCCT so the CAD face names written by FreeCAD
(or by :func:`write_step_xde`) survive.  BREP has no names, so faces are named
``face_<id>`` and can be renamed by the recipe.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pysmesh

UNIT_TO_M = {"mm": 0.001, "cm": 0.01, "m": 1.0, "in": 0.0254}


class GeometryError(RuntimeError):
    pass


def _digest(surface_type: str, area: float, centroid, bbox) -> str:
    payload = "|".join(
        [
            surface_type,
            f"{area:.9g}",
            ",".join(f"{x:.6f}" for x in centroid),
            ",".join(f"{x:.6f}" for x in bbox),
        ]
    )
    return hashlib.sha1(payload.encode("ascii", "ignore")).hexdigest()[:16]


@dataclass
class FaceRecord:
    id: int
    name: str
    surface_type: str
    area: float
    centroid: list[float]
    bbox: list[float]
    digest: str

    def as_dict(self) -> dict:
        return {
            "face_id": self.id,
            "name": self.name,
            "surface_type": self.surface_type,
            "area": self.area,
            "centroid": self.centroid,
            "bbox": self.bbox,
            "digest": self.digest,
        }


@dataclass
class GeometryModel:
    source: str
    shape: object
    faces: list[FaceRecord]
    solids: list[dict]
    unit_name: str
    length_unit: float
    face_labels: dict[int, str] = field(default_factory=dict)

    @property
    def face_by_id(self) -> dict[int, FaceRecord]:
        return {f.id: f for f in self.faces}

    def bbox(self) -> list[float]:
        if not self.faces:
            return [0, 0, 0, 0, 0, 0]
        boxes = np.asarray([f.bbox for f in self.faces], dtype=float)
        return [
            float(boxes[:, 0].min()),
            float(boxes[:, 1].min()),
            float(boxes[:, 2].min()),
            float(boxes[:, 3].max()),
            float(boxes[:, 4].max()),
            float(boxes[:, 5].max()),
        ]

    def as_dict(self) -> dict:
        return {
            "source": self.source,
            "unit_name": self.unit_name,
            "length_unit_m": self.length_unit,
            "bbox": self.bbox(),
            "faces": [f.as_dict() for f in self.faces],
            "solids": self.solids,
        }


def load_geometry(path: str | Path, units: str = "mm") -> GeometryModel:
    path = Path(path)
    if not path.exists():
        raise GeometryError(f"geometry not found: {path}")

    suffix = path.suffix.lower()
    face_labels: dict[int, str] = {}
    if suffix in {".step", ".stp"}:
        imported = pysmesh.read_step_xde(str(path))
        shape = pysmesh.load_brep(imported.brep)
        unit_name = imported.unit_name
        length_unit = float(imported.length_unit)
        face_labels = {int(x.id): str(x.name) for x in imported.face_labels if x.name}
    elif suffix == ".brep":
        shape = pysmesh.load_brep(path.read_bytes())
        unit_name = units.upper()
        length_unit = UNIT_TO_M[units]
    else:
        raise GeometryError(
            f"unsupported geometry format '{suffix}'; use STEP, STP or BREP"
        )

    faces: list[FaceRecord] = []
    for info in shape.faces():
        centroid = [float(x) for x in np.asarray(info.centroid, dtype=float)]
        bbox = [float(x) for x in np.asarray(info.bbox, dtype=float)]
        name = face_labels.get(int(info.id), f"face_{int(info.id)}")
        faces.append(
            FaceRecord(
                id=int(info.id),
                name=name,
                surface_type=str(info.surface_type),
                area=float(info.area),
                centroid=centroid,
                bbox=bbox,
                digest=_digest(str(info.surface_type), float(info.area), centroid, bbox),
            )
        )

    solids = []
    for solid in shape.solids():
        solids.append(
            {
                "id": int(solid.id),
                "volume": float(solid.volume),
                "bbox": [float(x) for x in np.asarray(solid.bbox, dtype=float)],
            }
        )

    return GeometryModel(
        source=str(path),
        shape=shape,
        faces=faces,
        solids=solids,
        unit_name=unit_name,
        length_unit=length_unit,
        face_labels=face_labels,
    )
