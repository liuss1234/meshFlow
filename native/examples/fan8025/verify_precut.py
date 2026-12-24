"""Check the final assembly against raw layer geometry and a physical weight witness.

All geometry in mm; no region/cell or face index is reused across meshes.
This test is independent of the local preview objective in precut.py.
"""

from argparse import ArgumentParser
import hashlib
import json
from pathlib import Path

import numpy as np
from readfoam import foam, layer_data


def layers(path, named):
    p, a, _, st, s, ids, o, n, nc, _ = foam(path, named=named)
    rec, rim, poly, stacks = layer_data(path, a, st, s, o, n, nc)
    # The writer converts mm -> m, uses %.17g and the independent reader
    # converts back to mm. Replay that one conversion on the input, then
    # demand bitwise equality. A decimal bin would silently alias changes
    # inside the bin while splitting nearly equal values on a bin edge.
    xyz = np.asarray(p if named else (p * 0.001) * 1000, dtype="<f8")

    # Compare geometry as oriented loops, allowing a cyclic shift of the origin.
    def key(f):
        v = a[st[f] : st[f] + s[f]]
        q = [xyz[i].tobytes() for i in v]
        i = q.index(min(q))
        return b"".join(q[i:] + q[:i])

    def fingerprint(rows):
        h = hashlib.sha256()
        for row in sorted(rows):
            h.update(len(row).to_bytes(4, "little"))
            h.update(row)
        return h.hexdigest()

    walls = fingerprint(bytes([int(d)]) + key(f) for f, d, _ in rec)
    intact = {f for f, (_, _, cap) in stacks.items() if len(cap) == 1}
    contacts = fingerprint(
        key(f) + b"".join(sorted(key(i) for i in cap)) for f, (_, _, cap) in stacks.items()
    )
    # Vertex set for all wedges, polygonal columns and termination cells.
    cnt = np.bincount(np.r_[o, n])
    quads = np.bincount(np.r_[o, n], weights=np.r_[s == 4, s[: len(n)] == 4])
    triangles = np.bincount(np.r_[o, n], weights=np.r_[s == 3, s[: len(n)] == 3])
    protected = poly | ((cnt == 5) & (quads == 3) & (triangles == 2))
    protected[rim] = True
    incidence = protected[o].copy()
    incidence[: len(n)] |= protected[n]
    # Cell numbering may change and faces may be reordered. Internal face
    # direction may also reverse when stored with the smaller owner first.
    keyed = np.unique(a[incidence[ids]])
    coordinates = np.unique(xyz[keyed].view("V24").reshape(-1))
    return {
        "walls": len(rec),
        "depths": np.bincount(rec[:, 1], minlength=5).tolist(),
        "wall_depth_sha256": walls,
        "polygon_columns": len(stacks),
        "shared": len(intact),
        "cap_sha256": contacts,
        "rim": len(rim),
        "protected_vertices": len(coordinates),
        "xyz_sha256": hashlib.sha256(coordinates.tobytes()).hexdigest(),
    }


def witness(path, ref):
    p, a, _, st, sz, ids, o, n, nc, _ = foam(path, named=True)
    anchors = np.array(ref["corners_mm"])
    # Require at least three (non-collinear) off-port anchors on the same
    # face. When they change do not infer identity from the nearest centre.
    anchors = anchors[np.abs(anchors[:, 1] + 19) > 1.0e-8]
    assert len(anchors) >= 3 and np.linalg.matrix_rank(anchors - anchors[0]) >= 2
    candidates = None
    for xyz in anchors:
        (vertex,) = np.nonzero(np.max(np.abs(p - xyz), axis=1) < 1.0e-9)[0]
        faces = set(map(int, ids[a == vertex]))
        candidates = faces if candidates is None else (candidates & faces)
    (f,) = [i for i in candidates if i < len(n)]
    uv = p[a[st[f] : st[f] + sz[f]]]
    mid = uv.mean(axis=0)
    vec = np.cross(uv - mid, np.roll(uv, -1, axis=0) - mid).sum(axis=0)
    vec /= np.linalg.norm(vec)
    counts = []
    h = []
    for c in [o[f], n[f]]:
        adj = o == c
        adj[: len(n)] |= n == c
        v = np.unique(a[adj[ids]])
        counts.append(len(v))
        h.append(float((p[v].mean(axis=0) - mid) @ vec))
    assert h[0] < 0 < h[1]
    return {
        "face": f,
        "fixed_corners": len(anchors),
        "center_mm": mid.tolist(),
        "cells": [int(o[f]), int(n[f])],
        "unique_points": counts,
        "signed_mm": h,
        "weight": min(-h[0], h[1]) / (h[1] - h[0]),
    }


def run(job, out, reference=None):
    q = job / "QFlux"
    fields = {}
    for label, folder in [("before", job / "blades"), ("assembled", q / "rotor")]:
        fields[label] = layers(folder, label == "assembled")
        print(label, fields[label], flush=True)
    fields["same"] = fields["before"] == fields["assembled"]
    if reference:
        ref = json.loads(reference.read_text("utf8"))["matched"]
        fields["witness"] = {
            k: witness(folder, ref)
            for k, folder in [("matched", q / "matched/stator"), ("assembled", q / "stator")]
        }
        print("weight", fields["witness"])
    with out.open("x", encoding="utf8") as f:
        json.dump(fields, f, indent=2)
    if not fields["same"]:
        raise ValueError("protected layer coordinates, wall depths or cap loops differ")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("job", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--reference", type=Path)
    run(**vars(ap.parse_args()))
