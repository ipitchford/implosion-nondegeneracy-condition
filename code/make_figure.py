#!/usr/bin/env python
"""make_figure.py [OUT_DIR [FIGURE_PATH]] -- the grid figure of the paper, from the scan outputs of a full run.

Each marker is one grid point l = d k/n at which the sign of K was certified (N = 600).  Nothing is
claimed between grid points.  Marker shape and colour give the sign; filling gives the class of
nu_infinity as decided by ball comparisons in scan_sign.py.  No assert statements; exit status 1 if a scan
file is missing.
"""
import os
import re
import sys
from fractions import Fraction

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "expected", "full")
FIG = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "..", "paper", "fig-grid.pdf")
DIMS = [2, 3, 4, 5, 6, 7, 8, 9, 10]
CASES = [(2, "1/10"), (3, "1/10"), (5, "1/2"), (5, "4/9"), (6, "1"), (7, "4/3"), (8, "2"), (9, "2"), (5, "3/5")]
ZEROS = {5: 0.567180005798950, 7: 2.0910202240935}       # midpoints of the certified intervals (for plotting only)
BLUE, ORANGE, GREY = "#0072B2", "#D55E00", "#8a8a8a"


def main():
    pts = []
    for d in DIMS:
        path = os.path.join(OUT, "scan_d%d.out" % d)
        if not os.path.isfile(path):
            print("missing", path)
            sys.exit(1)
        for line in open(path, encoding="utf-8"):
            m = re.match(r"d=(\d+) l=(\S+)\s+\(([0-9.]+)\)\s+(.*)$", line)
            if not m:
                continue
            l = Fraction(m.group(2))
            rest = m.group(4)
            if rest.startswith("REFUSED"):
                pts.append((d, float(l) / d, 0, None))
                continue
            mm = re.search(r"sign ([+-]\d)\s+beta=\S+ q=\S+\s+nu>0:(\w+)\s+nu>-2:(\w+)", rest)
            if not mm:
                print("line not understood:", line[:80])
                sys.exit(1)
            cls = "in" if mm.group(2) == "yes" else ("mid" if mm.group(3) == "yes" else "low")
            pts.append((d, float(l) / d, int(mm.group(1)), cls))
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    dense = {d for d in DIMS if sum(1 for p in pts if p[0] == d) > 50}      # rows with 79 points: smaller markers
    for sign, colour, marker in ((1, BLUE, "o"), (-1, ORANGE, "s")):
        for cls in ("in", "mid", "low"):
            for small in (False, True):
                sel = [p for p in pts if p[2] == sign and p[3] == cls and ((p[0] in dense) == small)]
                xs = [p[1] for p in sel]
                ys = [p[0] for p in sel]
                if not xs:
                    continue
                size = 9 if small else 22
                lw = 0.7 if small else 1.1
                if cls == "in":
                    ax.scatter(xs, ys, s=size, marker=marker, facecolors=colour, edgecolors=colour, linewidths=lw, zorder=3)
                else:
                    ax.scatter(xs, ys, s=size, marker=marker, facecolors="white", edgecolors=colour, linewidths=lw, zorder=3)
                    if cls == "low":
                        ax.scatter(xs, ys, s=1.5 if small else 3, marker=".", color=colour, zorder=4)
    for small in (False, True):
        sel = [p for p in pts if p[2] == 0 and ((p[0] in dense) == small)]
        ax.scatter([p[1] for p in sel], [p[0] for p in sel], s=7 if small else 14, marker="x", color=GREY, linewidths=0.6, zorder=2)
    for d, l in CASES:
        ax.scatter([float(Fraction(l)) / d], [d + 0.33], s=26, marker="v", color="black", zorder=5)
    for d, z in ZEROS.items():
        ax.plot([z / d, z / d], [d - 0.38, d + 0.38], color="black", linewidth=1.3, zorder=5)
        ax.annotate("zero", (z / d, d - 0.38), xytext=(0, -9), textcoords="offset points", ha="center", fontsize=7)
    ax.set_yticks(DIMS)
    ax.set_ylim(1.3, 10.7)
    ax.set_xlim(0, 1)
    ax.set_xlabel(r"$\ell/d$")
    ax.set_ylabel(r"dimension $d$")
    ax.grid(axis="y", color="#e0e0e0", linewidth=0.6, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    handles = [
        Line2D([], [], marker="o", linestyle="", markerfacecolor=BLUE, markeredgecolor=BLUE, markersize=5, label=r"$K>0$ (circle)"),
        Line2D([], [], marker="s", linestyle="", markerfacecolor=ORANGE, markeredgecolor=ORANGE, markersize=5, label=r"$K<0$ (square)"),
        Line2D([], [], marker="o", linestyle="", markerfacecolor="black", markeredgecolor="black", markersize=5, label=r"filled: $\nu_\infty>0$"),
        Line2D([], [], marker="o", linestyle="", markerfacecolor="white", markeredgecolor="black", markersize=5, label=r"open: $-2<\nu_\infty\leq 0$"),
        Line2D([], [], marker="$\\odot$", linestyle="", color="black", markersize=6, label=r"open with dot: $\nu_\infty\leq -2$"),
        Line2D([], [], marker="x", linestyle="", color=GREY, markersize=5, label="sign not decided at $N=600$"),
        Line2D([], [], marker="v", linestyle="", color="black", markersize=5, label="the nine cases"),
        Line2D([], [], marker="|", linestyle="", color="black", markersize=9, label="certified zero of $K$"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.17), ncol=4, fontsize=7.5, frameon=False,
              handletextpad=0.3, columnspacing=1.2)
    fig.tight_layout()
    fig.savefig(FIG, metadata={"CreationDate": None, "ModDate": None} if FIG.endswith(".pdf") else None)
    png = os.path.splitext(FIG)[0] + ".png"
    fig.savefig(png, dpi=200, metadata={"Software": None})
    print("wrote", FIG, "and", png, "from", len(pts), "grid points")
    sys.exit(0)


if __name__ == "__main__":
    main()
