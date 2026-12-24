"""Independent FV distributions for two different surface/layer plans.

Never substitute a nearest neighbour for a changed footprint. Compare only
bit-identical wall vertex sets, and retain the full unpaired populations,
including the lost and newly created columns. For an unchanged layer plan
use fv_columns and audit_joint_disks (stronger assertions) instead.
"""

from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from audit_joint_disks import disks
from fv_columns import evaluate
from joint_zones import rows, write


def wall_report(before, after, case):
    def layers(d):
        return json.loads((d / "quality_checks.json").read_text("utf8"))["wall_layers"]

    old, new = layers(before), layers(after)
    if old.keys() != new.keys():
        raise ValueError("missing named patch: " + case)
    for name, cur in new.items():
        if old[name]["target_layers"] != cur["target_layers"]:
            raise ValueError("different requested depth: " + name)
        rec = {"case": case, "patch": name}
        for prefix, item in [("old_", old[name]), ("", cur)]:
            for key in (
                "columns",
                "complete_columns",
                "planned_columns",
                "target_layers",
                "coverage",
                "wall_area_m2",
                "full_layer_area_m2",
            ):
                rec[prefix + key] = item[key]
            rec[prefix + "depth_histogram"] = json.dumps(item["depth_histogram"])
            for key, label in [
                ("first_height_m_p05_p50_p95", "height"),
                ("normal_center_distance_m_p05_p50_p95", "center"),
            ]:
                for q, val in zip(("05", "50", "95"), item[key]):
                    rec[prefix + label + "_mm_p" + q] = val * 1.0e3
        yield rec


def populations(old, new, case, columns):
    shared = old.keys() & new.keys()
    stats = {"case": case, "common": len(shared)}
    for prefix, values in [("old_", old), ("", new)]:
        stats[prefix + "columns"] = len(values)
        for q in ("E", "reference", "core_E_max"):
            a = np.array([v[q] for v in values.values()])
            if a.size:
                stats[prefix + q + "_p50"], stats[prefix + q + "_p95"] = np.percentile(a, [50, 95])
                stats[prefix + q + "_max"] = a.max()
    for key in sorted(old.keys() | new.keys()):
        a, b = old.get(key, {}), new.get(key, {})
        row = {
            "case": case,
            "wall_sha256": key,
            "match": "same_base" if a and b else ("old_only" if a else "new_only"),
            **{"old_" + f: v for f, v in a.items()},
            **b,
        }
        if key in shared:
            row.update(
                joined=int(a["pieces"] > 1 and b["pieces"] == 1),
                split=int(a["pieces"] == 1 and b["pieces"] > 1),
                delta=b["E"] - a["E"],
            )
        columns.append(row)
    return stats


def backs(a, b, hot_a, hot_b, case):
    x, bx, mx, hx = disks(a, hot_a)
    y, by, my, hy = disks(b, hot_b)
    common = x.keys() & y.keys()
    result = {"case": case, "same_base": len(common), "same_stack": 0, "joined": 0, "split": 0}
    left, right = set(), set()
    for key in common:
        bases, loop, donors, w, faces = x[key]
        steps, cap, owners, v, now = y[key]
        result["same_stack"] += int(bases == steps and loop == cap)
        if len(faces) > 1 and len(now) == 1:
            result["joined"] += 1
        elif len(faces) == 1 and len(now) > 1:
            result["split"] += 1
        else:
            continue
        left.update(bx(donors))
        right.update(by(owners))
    for prefix, good, bad in [("old_", mx, left), ("", my, right)]:
        result.update(
            zip(
                (prefix + k for k in ("back_faces", "back_triangles", "back65", "worst_back65")),
                good(bad),
            )
        )
    return result


def run(before, after, control, current, out):
    stats, columns, walls, backside = [], [], [], []
    for rec in rows(after / "comparison.csv"):
        case = rec["case"]
        a, b = before / case / "mesh", after / case / "mesh"
        walls.extend(wall_report(a, b, case))
        layer = Path("constant/polyMesh/meshflowLayers")
        if (a / layer).is_file() != (b / layer).is_file():
            raise ValueError("layer records missing on one side: " + case)
        if not (a / layer).is_file():
            continue
        old, new = evaluate(a), evaluate(b)
        if not old and not new:
            continue
        stat = populations(old, new, case, columns)
        hot = case.replace("/", "-") + ".csv"
        back = backs(a, b, control / hot, current / hot, case)
        assert len(old.keys() & new.keys()) == back["same_base"]
        stats.append(stat)
        backside.append(back)
        print(case, len(old), len(new), stat["common"], back["joined"], back["split"], flush=True)
    write(out / "step-walls.csv", walls)
    write(out / "fv-by-case.csv", stats)
    write(out / "fv-columns.csv", columns)
    write(out / "backs.csv", backside)
    write(out / "fv-joined.csv", [v for v in columns if v.get("joined")])
    print(len(walls), "walls;", len(stats), "pairs of FV distributions")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    for key in ("before", "after", "control", "current", "out"):
        ap.add_argument(key, type=Path)
    run(**vars(ap.parse_args()))
