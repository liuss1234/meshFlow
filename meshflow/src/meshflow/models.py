"""JSON contracts shared by the CLI, the MCP server and the mesh core."""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, Field, model_validator

Units = Literal["mm", "cm", "m", "in"]
PatchType = Literal["wall", "patch", "symmetry", "empty", "cyclic"]
BCType = Literal["wall", "inflow", "outflow", "symmetry", "farfield", "interface", "generic"]


class Selector(BaseModel):
    """Resolve a user/agent intent to one or more CAD faces."""

    kind: Literal["cad_face", "predicate", "region"] = "predicate"
    face_id: int | None = None
    face_ids: list[int] | None = None
    surface_type: str | None = None
    min_area: float | None = None
    max_area: float | None = None
    centroid: list[float] | None = None
    centroid_tol: float = 1e-2
    bbox: list[float] | None = None


class Selection(BaseModel):
    name: str
    selector: Selector
    patch_type: PatchType = "wall"
    bc_type: BCType = "generic"


class LocalSizing(BaseModel):
    selection: str
    size: float


class Sizing(BaseModel):
    global_size: float | None = None
    min_size: float | None = None
    growth: float | None = None
    local: list[LocalSizing] = Field(default_factory=list)


class BoundaryLayer(BaseModel):
    selection: str
    first_layer_height: float | None = None
    layers: int = 5
    growth_ratio: float = 1.2
    total_thickness: float | None = None


class Polyhedral(BaseModel):
    enabled: bool = False
    strategy: Literal["agglomerate", "native", "none"] = "none"
    # 六面体两两合并后有 10 个面，四面体合并后有 6 个面，默认值要覆盖常见单元。
    max_faces: int = 16


class ExportSpec(BaseModel):
    format: Literal["polymesh", "cgns", "cgns_compat", "solver", "vtk"]
    path: str


class GeometrySpec(BaseModel):
    path: str
    format: Literal["step", "brep", "iges"] | None = None


class Region(BaseModel):
    name: str
    geometry: GeometrySpec
    algorithm: Literal["netgen", "cartesian"] = "netgen"
    selections: list[Selection] = Field(default_factory=list)
    sizing: Sizing = Field(default_factory=Sizing)
    boundary_layer: BoundaryLayer | None = None
    polyhedral: Polyhedral = Field(default_factory=Polyhedral)


class InterfaceSide(BaseModel):
    region: str
    selection: str


class Interface(BaseModel):
    name: str
    side_a: InterfaceSide
    side_b: InterfaceSide
    motion: Literal["fixed", "mrf", "sliding"] = "fixed"
    conformity: Literal["auto", "conformal", "nonconformal"] = "auto"
    axis: list[float] | None = None
    origin: list[float] | None = None
    angular_velocity: float = 0.0


class Recipe(BaseModel):
    schema_version: str = "1.0"
    units: Units = "mm"
    geometry: GeometrySpec | None = None
    algorithm: Literal["netgen", "cartesian"] = "netgen"
    selections: list[Selection] = Field(default_factory=list)
    sizing: Sizing = Field(default_factory=Sizing)
    boundary_layer: BoundaryLayer | None = None
    polyhedral: Polyhedral = Field(default_factory=Polyhedral)
    regions: list[Region] = Field(default_factory=list)
    interfaces: list[Interface] = Field(default_factory=list)
    export: list[ExportSpec] = Field(default_factory=list)

    @model_validator(mode="after")
    def validate_topology(self) -> "Recipe":
        if (self.geometry is None) == (not self.regions):
            raise ValueError("recipe must define either geometry or at least one region")
        if self.geometry is not None and self.interfaces:
            raise ValueError("single-region recipes cannot define interfaces")

        region_names = [region.name for region in self.regions]
        if len(region_names) != len(set(region_names)):
            raise ValueError("region names must be unique")
        selection_names = {
            region.name: {selection.name for selection in region.selections}
            for region in self.regions
        }
        for region in self.regions:
            names = [selection.name for selection in region.selections]
            if len(names) != len(set(names)):
                raise ValueError(f"selection names in region '{region.name}' must be unique")

        interface_names = [interface.name for interface in self.interfaces]
        if len(interface_names) != len(set(interface_names)):
            raise ValueError("interface names must be unique")
        for interface in self.interfaces:
            if interface.side_a == interface.side_b:
                raise ValueError(f"interface '{interface.name}' sides must be different")
            for side in (interface.side_a, interface.side_b):
                if side.region not in region_names:
                    raise ValueError(
                        f"interface '{interface.name}' references unknown region '{side.region}'"
                    )
                if side.selection not in selection_names.get(side.region, set()):
                    raise ValueError(
                        f"interface '{interface.name}' references unknown selection "
                        f"'{side.region}/{side.selection}'"
                    )
            if interface.motion == "sliding" and interface.conformity == "conformal":
                raise ValueError("sliding interfaces do not support forced conformal mode")
            if interface.motion in {"mrf", "sliding"}:
                if interface.axis is None or len(interface.axis) != 3:
                    raise ValueError(
                        f"interface '{interface.name}' requires a three-component axis"
                    )
                if interface.origin is None or len(interface.origin) != 3:
                    raise ValueError(
                        f"interface '{interface.name}' requires a three-component origin"
                    )
        return self


class Fingerprint(BaseModel):
    surface_type: str
    area: float
    centroid: list[float]
    bbox: list[float] | None = None
    digest: str


class NamedSelection(BaseModel):
    name: str
    dimension: int = 2
    face_ids: list[int]
    fingerprints: list[Fingerprint]
    patch_type: PatchType = "wall"
    bc_type: BCType = "generic"
    export_name: str


class NamesFile(BaseModel):
    schema_version: str = "1.0"
    model: dict[str, Any]
    selections: list[NamedSelection] = Field(default_factory=list)


class Artifact(BaseModel):
    path: str
    sha256: str
    bytes: int


class Manifest(BaseModel):
    schema_version: str = "1.0"
    job_id: str
    status: Literal["ok", "failed"]
    units: str
    versions: dict[str, str] = Field(default_factory=dict)
    input_sha256: str | None = None
    recipe_sha256: str | None = None
    stats: dict[str, Any] = Field(default_factory=dict)
    quality: dict[str, Any] = Field(default_factory=dict)
    patches: list[dict[str, Any]] = Field(default_factory=list)
    artifacts: list[Artifact] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    error: str | None = None
