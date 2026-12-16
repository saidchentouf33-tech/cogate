#!/usr/bin/env python3
"""
Draw docs/architecture.png — the CoGate two-layer schematic.

    python docs/make_architecture_figure.py

Plain matplotlib; no project helpers needed. Writes the PNG beside this file
at 400 dpi, 7 inches wide.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

OUT = Path(__file__).resolve().parent / "architecture.png"
NAVY, BLUE, AMBER, RED, GREY = "#1F3864", "#2E6B8A", "#E8A33D", "#B03A2E", "#8A8A8A"

plt.rcParams.update({"figure.dpi": 400, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "pdf.fonttype": 42,
                     "ps.fonttype": 42, "font.size": 9})

fig = plt.figure(figsize=(7.0, 5.45))
ax = fig.add_axes([0.015, 0.012, 0.97, 0.976])
ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 100)


def box(x0, y0, x1, y1, fc, ec, lw=0.9):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0,
                                boxstyle="round,pad=0.35,rounding_size=1.6",
                                fc=fc, ec=ec, lw=lw, zorder=2))


def arrow(y_from, y_to, x=50, color=NAVY, lw=1.3):
    ax.annotate("", (x, y_to), (x, y_from),
                arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.55",
                                lw=lw, color=color, shrinkA=0, shrinkB=0), zorder=3)


# input
box(31, 92.0, 69, 99.0, "#EDF2F9", "#9DB6D4")
ax.text(50, 95.5, "annotated genomes", ha="center", va="center", fontsize=9, color=NAVY)
arrow(91.6, 87.6)

# Group 1
box(5, 61.5, 95, 87.2, "#C9DCEE", "#6D96BE", lw=1.1)
ax.text(8.5, 83.4, "Group 1", ha="left", va="center", fontsize=10, fontweight="bold", color=NAVY)
ax.text(21.5, 83.4, "— compatibility gate", ha="left", va="center", fontsize=10, color=NAVY)
ax.text(91.5, 83.4, "mandatory · fixed · domain-independent", ha="right", va="center",
        fontsize=7, style="italic", color="#45617F")
ax.plot([8.5, 91.5], [80.3, 80.3], lw=.7, color="#8FAECB", zorder=3)
ax.text(8.5, 76.4, "for every ORDERED pair  A → B :", ha="left", va="center", fontsize=8.5, color=NAVY)
ax.text(11.5, 71.6, "does B carry an immunity determinant", ha="left", va="center", fontsize=10.0, color="#15294A")
ax.text(11.5, 67.0, "for each antagonistic trait A produces?", ha="left", va="center", fontsize=10.0, color="#15294A")
ax.text(8.5, 63.2, "A → B and B → A are different questions", ha="left", va="center",
        fontsize=7, style="italic", color="#45617F")

mx, my, cs = 70.0, 64.4, 3.55
V = [[None, "c", "b"], ["c", None, "b"], ["x", "x", None]]
CMAP = {"c": BLUE, "b": RED, "x": AMBER}
for i in range(3):
    for j in range(3):
        v = V[i][j]
        ax.add_patch(Rectangle((mx + j * cs, my + (2 - i) * cs), cs * .88, cs * .88,
                               fc="#E2E2E2" if v is None else CMAP[v], ec="white", lw=.9, zorder=3))
ax.text(mx + 1.5 * cs - cs * .06, my + 3 * cs + 1.0, "producer → target",
        ha="center", va="bottom", fontsize=7, color="#45617F")
for k, (lab, col) in enumerate([("clear", BLUE), ("caution", AMBER), ("blocked", RED)]):
    yy = 73.6 - k * 3.5
    ax.add_patch(Rectangle((83.0, yy), 2.4, 2.4, fc=col, ec="none", zorder=3))
    ax.text(86.3, yy + 1.2, lab, ha="left", va="center", fontsize=7, color="#45617F")

# the gate acts
arrow(61.1, 55.4, color=RED, lw=1.5)
ax.text(52.5, 58.2, "combinations that fail are", ha="left", va="center", fontsize=8, color="#5A5A5A")
ax.text(52.5, 55.4, "REMOVED,", ha="left", va="center", fontsize=8.5, fontweight="bold", color=RED)
ax.text(63.0, 55.4, "not down-weighted", ha="left", va="center", fontsize=8, color="#5A5A5A")

sx, sw, sg = 6.0, 2.05, 0.55
kept = {2, 9, 14}
for k in range(16):
    ax.add_patch(Rectangle((sx + k * (sw + sg), 57.4), sw, 2.3,
                           fc=BLUE if k in kept else "#D8D8D8", ec="none", zorder=3))
ax.text(sx, 54.6, "1,013 combinations", ha="left", va="center", fontsize=7, color="#7A7A7A")
ax.text(sx + 15 * (sw + sg) + sw, 54.6, "a short list survives", ha="right", va="center",
        fontsize=7, color=BLUE)

# Group 2
box(5, 28.0, 95, 50.5, "#AECAE4", "#5B86B0", lw=1.1)
ax.text(8.5, 46.8, "Group 2", ha="left", va="center", fontsize=10, fontweight="bold", color=NAVY)
ax.text(22.0, 46.8, "— objective ranking", ha="left", va="center", fontsize=10, color=NAVY)
ax.text(91.5, 46.8, "you write this one", ha="right", va="center", fontsize=7,
        style="italic", color="#2F4A68")
ax.plot([8.5, 91.5], [43.7, 43.7], lw=.7, color="#7FA3C4", zorder=3)
ax.text(11.5, 38.6, "rank the survivors on the genes", ha="left", va="center",
        fontsize=10.5, color="#15294A")
ax.text(11.5, 34.0, "your own field cares about", ha="left", va="center",
        fontsize=10.5, color="#15294A")
ax.text(8.5, 30.0, "phosphate · nitrogen · digestion · fermentation · whatever you study",
        ha="left", va="center", fontsize=7, style="italic", color="#2F4A68")
arrow(27.6, 21.5)

# output
box(13, 11.5, 87, 21.0, "#F2E3D0", "#C9A077", lw=1.1)
ax.text(50, 17.6, "consortia whose members can coexist",
        ha="center", va="center", fontsize=10, color="#5E3F18")
ax.text(50, 13.7, "and, for each, the genes gene content could not settle",
        ha="center", va="center", fontsize=7.5, style="italic", color="#866131")

ax.plot([5, 95], [7.2, 7.2], ls=(0, (3, 2.5)), lw=.9, color="#C0C0C0")
ax.text(5, 4.4, "computed from genome assemblies alone; how to resolve what is open is the reader's decision",
        ha="left", va="center", fontsize=7.5, style="italic", color=GREY)
ax.text(95, 4.4, "CoGate", ha="right", va="center", fontsize=8.5, fontweight="bold", color=NAVY)

fig.savefig(OUT)
print("wrote", OUT)
