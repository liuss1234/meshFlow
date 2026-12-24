"""Registered planar views of real, separately named Y=-19 mm patch faces.

Pass the two assembled QFlux folders, a folder containing the independent
paired end-<zone>-hot.csv probes and an output PNG. All indices are local.
"""

from argparse import ArgumentParser
import csv
from itertools import islice
from pathlib import Path
import re
import numpy as np
from sections import B, R, ink, muted, teal, plt, PolyCollection, Rectangle


def surface(path, zone):
    d = path / zone / "constant/polyMesh"
    ports = {}
    for name, n, start in re.findall(
        r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);", (d / "boundary").read_text("utf8")
    ):
        if name == "interface_rs_" + zone or name in ("wall_rs_inner", "wall_rs_outer"):
            ports.update(dict.fromkeys(range(int(start), int(start) + int(n)), name))
    assert len(set(ports.values())) == 2
    with (d / "points").open() as stream:
        for line in stream:
            if line.strip() == "(":
                break
        data = stream.read().rsplit("\n)", 1)[0]
    p = np.fromstring(data.replace("(", " ").replace(")", " "), sep=" ").reshape(-1, 3) * 1000
    faces = {}
    with (d / "faces").open() as stream:
        for line in stream:
            if line.strip() == "(":
                break
        for i, line in enumerate(islice(stream, min(ports), max(ports) + 1), min(ports)):
            if i not in ports:
                continue
            row = np.fromstring(line.split("(")[1].split(")")[0], sep=" ", dtype=int)
            assert np.max(np.abs(p[row, 1] + 19.0)) < 1.0e-7
            faces[i] = (p[row][:, [0, 2]], ports[i].startswith("wall_"))
    assert set(faces) == set(ports)
    return faces


def main(left, right, probe, out):
    fig = plt.figure(figsize=(14.5, 10), facecolor="white", dpi=156)
    fig.text(0.038, 0.948, "8025  /  沿轴向看转静接口的真实分片", fontproperties=B, color=ink, size=18)
    fig.text(
        0.038,
        0.906,
        "Y = −19 mm    ·    每行使用同一位置、方向和比例。横向沿切线，向上为径向外侧。红色为本版实测偏斜 > 4 的面。",
        fontproperties=R,
        color=muted,
        size=11,
    )
    fig.text(0.96, 0.948, "8025    /    MeshFlow", ha="right", fontproperties=B, color=teal, size=13)
    idx = 0
    for zone in ("rotor", "stator"):
        with (probe / f"end-{zone}-hot.csv").open(encoding="utf-8-sig") as f:
            hot = [r for r in csv.DictReader(f) if r["zone"] == "boundary" and float(r["skew"]) > 4.0]
        views = [surface(path, zone) for path in [left, right]]
        bad = [
            {int(r["id"]): r for r in hot if r["run"] == side and int(r["id"]) in view}
            for side, view in zip(("before", "after"), views)
        ]
        assert [len(v) for v in bad] == [sum(r["run"] == k for r in hot) for k in ("before", "after")]
        for i in ([0] if zone == "rotor" else [0, 1]):
            row = max(bad[i].values(), key=lambda v: float(v["skew"]))
            point = np.array([float(row["x_mm"]), float(row["z_mm"])])
            radial = point / np.linalg.norm(point)
            basis = np.array([[radial[1], radial[0]], [-radial[0], radial[1]]])
            subtitle = ("转子内圈 · 旧峰值位置", "静子外圈 · 旧峰值位置", "静子外圈 · 剩余峰值位置")[idx]
            w = [0.22, 0.75, 0.9][idx]
            h = w * 0.402
            top = 0.85 - idx * 0.274
            idx += 1
            for j, (tag, view, red) in enumerate(zip(("front02c", "cut03"), views, bad)):
                x = 0.037 + 0.48 * j
                fig.text(x, top, tag + "   /   " + subtitle, fontproperties=B, color=ink, size=11)
                fig.text(
                    x + 0.44,
                    top,
                    f"X {point[0]:.3f}    Z {point[1]:.3f} mm",
                    ha="right",
                    fontproperties=R,
                    size=9,
                    color=teal,
                )
                ax = fig.add_axes([x, top - 0.239, 0.442, 0.224])
                ax.set_aspect("equal")
                ax.set(xticks=[], yticks=[], xlim=(-0.5 * w, 0.5 * w), ylim=(-0.5 * h, 0.5 * h))
                ax.set_facecolor("#edf2f5")
                for sp in ax.spines.values():
                    sp.set_visible(False)
                patches = [[], [], []]
                for k, (pts, wall) in view.items():
                    uv = (pts - point) @ basis
                    if np.any(uv.min(0) > [0.5 * w, 0.5 * h]) or np.any(uv.max(0) < [-0.5 * w, -0.5 * h]):
                        continue
                    patches[2 if k in red else int(wall)].append(uv)
                for col, items in zip(["#a5dcd9", "#fdd198", "#ea493b"], patches):
                    if items:
                        ax.add_collection(
                            PolyCollection(items, facecolors=col, linewidths=0.70, edgecolors="#284d62")
                        )
                a = w * 0.46
                b = h * 0.36
                scale = 0.025 if zone == "rotor" else 0.1
                ax.add_patch(
                    Rectangle(
                        (a - scale - 0.03 * w, b - 0.15 * h),
                        scale + 0.06 * w,
                        0.21 * h,
                        fc="white",
                        alpha=0.92,
                        zorder=9,
                    )
                )
                ax.plot([a - scale, a], [b, b], c=ink, lw=2, zorder=11)
                ax.text(
                    a - 0.5 * scale,
                    b - h * 0.04,
                    f"{scale:g} mm",
                    color=ink,
                    ha="center",
                    size=9,
                    va="top",
                    zorder=11,
                )
    for j, (color, label) in enumerate(
        [
            ("#a5dcd9", "通流面"),
            ("#fdd198", "外露壁面"),
            ("#ea493b", "偏斜超限"),
            ("#edf2f5", "该区网格以外"),
        ]
    ):
        x = 0.038 + j * 0.145
        fig.add_artist(Rectangle((x, 0.024), 0.015, 0.016, fc=color, transform=fig.transFigure))
        fig.text(x + 0.022, 0.024, label, fontproperties=R, size=10, color=ink)
    fig.text(
        0.96,
        0.024,
        "按成品边界面绘制，不显示内部网格",
        fontproperties=R,
        size=10,
        color=muted,
        ha="right",
    )
    fig.savefig(out)
    plt.close(fig)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    for name in ("left", "right", "probe", "out"):
        ap.add_argument(name, type=Path)
    main(**vars(ap.parse_args()))
