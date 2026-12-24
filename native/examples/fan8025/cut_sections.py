"""Registered sections in mm, from the final FOUR named polyMesh zones only."""

from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
from sections import (
    base,
    section,
    paint,
    ink,
    teal,
    pale,
    muted,
    blue,
    aqua,
    amber,
    B,
    R,
    LineCollection,
    PathPatch,
    Rectangle,
    plt,
)
from readfoam import foam
from assemble import digest


ZONES = ("inlet", "rotor", "stator", "outlet")
PALETTE = ("#c1ddf5", "#bce8e1", "#f8dfb1", "#d8dcfa")


def read(job):
    all_zones = {}
    hashes = {}
    for name in ZONES:
        d = job / name
        pm = d / "constant/polyMesh"
        hashes[name] = {
            f: digest(pm / f)
            for f in ["points", "faces", "owner", "neighbour", "boundary", "meshflowLayers"]
            if (pm / f).is_file()
        }
        m = foam(d, named=True)
        # [X,Z,Y] => axial Y vertical on the sheet; the second plane
        # [Z,X,Y] runs through the former inboard clipping defect.
        data = {"outer": section(d, 2.916, True, (np.zeros(3), np.eye(3)[:, [0, 2, 1]]), mesh=m)}
        if name in ("stator", "rotor"):
            data["bore"] = section(d, 7.073, True, (np.zeros(3), np.eye(3)[:, [2, 0, 1]]), mesh=m)
        if name == "rotor":
            data["tip"] = section(d, -10.50, True, mesh=m)
            data["fillet"] = section(d, -3.027, True, mesh=m)
        all_zones[name] = data
        del m
    return all_zones, hashes


def overlay(fig, pos, data, kind, center, width, height, scale, detail=False):
    ax = fig.add_axes(pos)
    ax.set_facecolor(pale)
    ax.set_aspect("equal")
    x, y = center
    ax.set(xlim=(x - width / 2, x + width / 2), ylim=(y - height / 2, y + height / 2), xticks=[], yticks=[])
    for spine in ax.spines.values():
        spine.set_visible(False)
    for zone, fc in zip(ZONES, PALETTE):
        if kind not in data[zone]:
            continue
        edges, wall, shape, _ = data[zone][kind]
        ax.add_patch(PathPatch(shape, facecolor=fc, edgecolor="none"))
        for lines, c, lw in [
            (edges, blue, 0.40 if detail else 0.13),
            (wall, ink, 0.68 if detail else 0.48),
        ]:
            ax.add_collection(LineCollection(lines, colors=c, linewidths=lw, alpha=0.96, capstyle="round"))
    u = x + 0.45 * width
    v = y - 0.41 * height
    ax.add_patch(
        Rectangle(
            (u - scale - width * 0.03, v - height * 0.035),
            scale + 0.06 * width,
            0.142 * height,
            fc="white",
            ec="none",
            zorder=10,
        )
    )
    ax.plot([u - scale, u], [v, v], color=ink, lw=1.6, zorder=12)
    ax.text(u - 0.5 * scale, v + height * 0.017, f"{scale:g} mm", color=ink, size=9, ha="center", zorder=12)
    return ax


def panels(fig, both, spec, layer=False):
    for i, (name, data) in enumerate(zip(("front02c", "cut03"), both)):
        left = 0.033 + i * 0.48
        for j, (kind, c, w, h, s, title, note) in enumerate(spec):
            top = 0.834 - 0.392 * j
            fig.text(left, top, name + "    /    " + title, fontproperties=B, size=12, color=ink)
            fig.text(left + 0.448, top, note, ha="right", fontproperties=R, size=10, color=teal)
            if layer:
                paint(fig, [left, top - 0.346, 0.454, 0.327], data["rotor"][kind], *c, w, h, s, 0.42, True)
            else:
                ax = overlay(fig, [left, top - 0.346, 0.454, 0.327], data, kind, c, w, h, s, True)
                anchor = (37.3598, -19.09384) if kind == "outer" else (-17.80751, -19.0)
                ax.plot(*anchor, marker="o", markeredgecolor="#bd320b", markeredgewidth=1.6, ms=14, markerfacecolor="none", zorder=21)
    if layer:
        legend = [
            (aqua, "棱柱层"),
            (amber, "局部收口"),
            ("#a6c8df", "多面体核心"),
            ("#a795e7", "整顶相邻核心"),
        ]
    else:
        legend = [(PALETTE[1], "转子"), (PALETTE[2], "静子"), ("#bd320b", "圆圈：旧版问题位置投影")]
    for i, (col, name) in enumerate(legend):
        x = 0.038 + i * 0.131
        fig.add_artist(Rectangle((x, 0.032), 0.015, 0.017, fc=col, transform=fig.transFigure))
        fig.text(x + 0.019, 0.032, name, fontproperties=R, color=ink, size=10)
    fig.text(
        0.958, 0.032, "相同坐标与比例  /  非流场模拟", ha="right", fontproperties=R, color=muted, size=10
    )


def main():
    ap = ArgumentParser(description=__doc__)
    for key in ("before", "after", "out"):
        ap.add_argument(key, type=Path)
    a = ap.parse_args()
    a.out.mkdir(exist_ok=False, parents=True)
    both = []
    info = []
    for job in [a.before, a.after]:
        data, ids = read(job)
        both.append(data)
        info.append(dict(source=str(job), sha256=ids))
    (a.out / "sources.json").write_text(json.dumps(info, indent=2), "utf8")

    def save(fig, name):
        fig.savefig(a.out / (name + ".png"))
        plt.close(fig)

    fig = base(
        "8025  /  四区装配后的轴向剖切",
        "cut03    ·    Z = 2.916 mm    ·    左侧显示完整进出口，右侧放大风扇和两侧流道，分区独立上色",
    )
    overlay(fig, [0.023, 0.081, 0.30, 0.75], data, "outer", (0, -245), 430, 866, 100)
    overlay(fig, [0.335, 0.164, 0.635, 0.61], data, "outer", (0, -11.5), 81, 43, 10)
    for i, (label, col) in enumerate(zip(["入口域", "转子域", "静子域", "出口域"], PALETTE)):
        x = 0.374 + i * 0.143
        fig.add_artist(Rectangle((x, 0.086), 0.018, 0.023, fc=col, transform=fig.transFigure))
        fig.text(x + 0.025, 0.086, label, fontproperties=B, size=11, color=ink)
    save(fig, "assembly")
    fig = base(
        "8025  /  转静接口局部对比",
        "装配后的独立体网格    ·    Y = −19 mm    ·    上下两侧为非共形配对，不要求节点逐一重合",
    )
    panels(
        fig,
        both,
        [
            ("outer", (37.5, -19.05), 2.1, 0.88, 0.4, "静子外圈与相邻内面", "Z = 2.916 mm"),
            ("bore", (-17.79, -19.0), 2.25, 0.95, 0.4, "转子内圈", "X = 7.073 mm"),
        ],
    )
    save(fig, "ports")
    fig = base(
        "8025  /  叶尖、圆角与层顶过渡",
        "四区装配后    ·    根据棱柱层记录和真实单元邻接上色；紫色标识直接与完整多边形顶面相邻的核心单元",
    )
    panels(
        fig,
        both,
        [
            ("tip", (2.35, 36.87), 7.5, 3.14, 1.0, "叶尖间隙", "Y = −10.500 mm"),
            ("fillet", (-25.8, -25.05), 3.1, 1.30, 0.4, "小圆角收口", "Y = −3.027 mm"),
        ],
        True,
    )
    save(fig, "blade")


if __name__ == "__main__":
    main()
