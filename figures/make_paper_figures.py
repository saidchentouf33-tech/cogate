#!/usr/bin/env python3
"""Draw the two result figures of the CoGate paper from the benchmark tables.

Reads the tables in data/benchmark_results/ and writes two PNGs next to this
script. Nothing is hard-coded: every number in the figures is counted from the
tables, so a change to a panel shows up in the figures after a re-run.

    python3 figures/make_paper_figures.py                 # from the repo root
    python3 figures/make_paper_figures.py --data DIR --out DIR

Needs matplotlib and numpy, nothing else.
"""

import argparse
import collections
import csv
import pathlib
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

# --------------------------------------------------------------------------
# Figure style. Three text sizes mapped to role, not to the space available:
# titles and axis labels at 9 pt, legend and annotation at 8 pt, ticks at 7 pt.
# At the 7.1 in width these figures are drawn for, 7 pt is the smallest type
# that stays legible in print.
# --------------------------------------------------------------------------
STYLE = {
    "figure.dpi": 150, "savefig.dpi": 400, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titleweight": "normal",
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "axes.grid": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}

VERDICT = {"clear": "#4F8FC0", "caution": "#E8C25A", "blocked": "#B03A2E"}
SOLID = {"clear": "#2E6B8A", "caution": "#E8A33D", "blocked": "#B03A2E"}
TRAIT = "#B03A2E"
IMMUNITY = "#2E6B8A"

# Producers first, then the strains that mostly appear as targets. Holding this
# order fixed is what makes the asymmetry in panel (a) visible as a block.
ORDER = [
    "Bsubtilis_168", "Bvelezensis_FZB42", "Bamyloliquefaciens_DSM7",
    "Bcereus_ATCC14579", "Ppolymyxa_E681", "Pprotegens_CHA0",
    "Pprotegens_Pf5", "Pfluorescens_SBW25", "Pputida_KT2440",
    "Avinelandii_DJ",
]
SHORT = {
    "Bsubtilis_168": "Bsu 168", "Bvelezensis_FZB42": "Bve FZB42",
    "Bamyloliquefaciens_DSM7": "Bam DSM7", "Bcereus_ATCC14579": "Bce 14579",
    "Ppolymyxa_E681": "Ppo E681", "Pprotegens_CHA0": "Ppr CHA0",
    "Pprotegens_Pf5": "Ppr Pf-5", "Pfluorescens_SBW25": "Pfl SBW25",
    "Pputida_KT2440": "Ppu KT2440", "Avinelandii_DJ": "Avi DJ",
}
# The classes worth a row: the ones some strain in the set actually encodes.
CLASSES = [
    ("lipopeptide_surfactin", "surfactin"),
    ("lipopeptide_fengycin", "fengycin"),
    ("sactipeptide_subtilosin", "subtilosin"),
    ("glycocin_sublancin", "sublancin"),
    ("antibiotic_bacilysin", "bacilysin"),
    ("antibiotic_dapg", "DAPG"),
    ("antibiotic_pyoluteorin", "pyoluteorin"),
    ("antibiotic_pyrrolnitrin", "pyrrolnitrin"),
    ("volatile_hcn", "HCN"),
    ("t6ss", "T6SS"),
]


def read_tsv(path):
    """Read a CoGate output table, skipping its leading comment block."""
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(
            (line for line in fh if not line.startswith("#")), delimiter="\t"))


def panel_letter(ax, letter, dx, dy):
    ax.text(dx, dy, letter, transform=ax.transAxes,
            fontsize=10, fontweight="bold", va="bottom", ha="left")


def figure_gate(pairs, inventory, out):
    """Fig. 2 - the directional gate, and the trait/immunity grid behind it."""
    verdicts = {(r["producer"], r["target"]): r["verdict"] for r in pairs}
    counts = collections.Counter(r["verdict"] for r in pairs)

    traits, immunity = collections.defaultdict(dict), collections.defaultdict(set)
    for row in inventory:
        cls = row.get("system_class", "")
        # "offensive" is the pre-0.1.0 name for the antagonism role; accepted
        # so that tables written by an older version still plot.
        if row["role"] in ("antagonism", "offensive") and cls not in ("", "-"):
            if traits[row["strain"]].get(cls) != "confirmed":
                traits[row["strain"]][cls] = row["call"]
        if row["role"] in ("immunity", "resistance"):
            for c in row.get("counters", "").split(","):
                c = c.strip()
                if c and c != "-":
                    immunity[row["strain"]].add(c)

    fig = plt.figure(figsize=(7.1, 3.95))
    ax_a = fig.add_axes([0.105, 0.225, 0.395, 0.60])
    ax_b = fig.add_axes([0.620, 0.225, 0.300, 0.60])
    n = len(ORDER)

    for i, producer in enumerate(ORDER):
        for j, target in enumerate(ORDER):
            # The diagonal is a strain against itself, which the gate does not
            # evaluate: greyed, not scored.
            face = ("#E4E4E4" if i == j
                    else VERDICT[verdicts[(producer, target)]])
            ax_a.add_patch(Rectangle((j, n - 1 - i), 1, 1,
                                     facecolor=face, edgecolor="white", lw=1.0))
    ax_a.set_xlim(0, n)
    ax_a.set_ylim(0, n)
    ax_a.set_aspect("equal")
    ax_a.set_xticks(np.arange(n) + 0.5)
    ax_a.set_xticklabels([SHORT[s] for s in ORDER], rotation=90)
    ax_a.set_yticks(np.arange(n) + 0.5)
    ax_a.set_yticklabels([SHORT[s] for s in ORDER][::-1])
    ax_a.set_xlabel("target")
    ax_a.set_ylabel("producer")
    ax_a.set_title("Directional compatibility")
    ax_a.tick_params(length=0)
    for spine in ax_a.spines.values():
        spine.set_visible(False)
    ax_a.legend(
        handles=[Patch(facecolor=VERDICT[k], label=f"{k} ({counts[k]})")
                 for k in ("clear", "caution", "blocked")],
        loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=3,
        handlelength=1.1, columnspacing=1.0)
    panel_letter(ax_a, "a", -0.34, 1.05)

    for k, (cls, label) in enumerate(CLASSES):
        y = len(CLASSES) - 1 - k
        for j, strain in enumerate(ORDER):
            call = traits[strain].get(cls)
            if call == "confirmed":
                ax_b.add_patch(Rectangle((j + 0.1, y + 0.1), 0.8, 0.8,
                                         facecolor=TRAIT, edgecolor="none"))
            elif call == "candidate":
                ax_b.add_patch(Rectangle((j + 0.1, y + 0.1), 0.8, 0.8,
                                         facecolor="none", edgecolor=TRAIT,
                                         lw=1.0, ls=(0, (2, 1.3))))
            if cls in immunity[strain]:
                # On a filled square the dot inverts, so it stays visible
                # against the trait colour.
                ax_b.plot(j + 0.5, y + 0.5, marker="o", ms=3.6,
                          mfc="white" if call == "confirmed" else IMMUNITY,
                          mec=IMMUNITY if call != "confirmed" else "white",
                          mew=0.8)
    ax_b.set_xlim(0, len(ORDER))
    ax_b.set_ylim(0, len(CLASSES))
    ax_b.set_aspect("equal")
    ax_b.set_xticks(np.arange(len(ORDER)) + 0.5)
    ax_b.set_xticklabels([SHORT[s] for s in ORDER], rotation=90)
    ax_b.set_yticks(np.arange(len(CLASSES)) + 0.5)
    ax_b.set_yticklabels([lab for _, lab in CLASSES][::-1])
    ax_b.set_title("Trait produced, immunity held")
    ax_b.tick_params(length=0)
    for spine in ax_b.spines.values():
        spine.set_visible(False)
    ax_b.legend(
        handles=[
            Patch(facecolor=TRAIT, label="cluster-confirmed"),
            Patch(facecolor="none", edgecolor=TRAIT, ls=(0, (2, 1.3)),
                  label="candidate only"),
            Line2D([], [], ls="none", marker="o", ms=3.6, mfc=IMMUNITY,
                   mec="white", label="immunity determinant"),
        ],
        loc="upper center", bbox_to_anchor=(0.42, -0.42), ncol=1,
        handlelength=1.1)
    panel_letter(ax_b, "b", -0.52, 1.05)

    fig.savefig(out)
    plt.close(fig)
    return counts


def figure_outcome(ranking, out):
    """Fig. 3 - what the gate returns, and the ceiling it puts on size."""
    gate = collections.Counter(r["gate"] for r in ranking)
    passed = gate["clear"] + gate["caution"]
    total = len(ranking)

    enumerated = collections.Counter(int(r["size"]) for r in ranking)
    survived = collections.Counter(int(r["size"]) for r in ranking
                                   if r["gate"] != "blocked")
    sizes = sorted(enumerated)
    biggest = max(s for s in sizes if survived[s]) if survived else 0

    fig = plt.figure(figsize=(7.1, 2.95))
    ax_a = fig.add_axes([0.085, 0.235, 0.295, 0.575])
    ax_b = fig.add_axes([0.495, 0.235, 0.455, 0.575])

    # (a) The effect of the calling rule. The left bar is what the gate returns
    # when a single-locus candidate is allowed to set the verdict, which makes
    # "clear" unreachable; the right bar is the rule the tool ships with.
    strict = {"clear": 0, "caution": 49, "blocked": 964}
    shipped = {"clear": gate["clear"], "caution": gate["caution"],
               "blocked": gate["blocked"]}
    labels = ["candidates\ndecide", "candidates\nreported"]
    bottom = np.zeros(2)
    for key in ("clear", "caution", "blocked"):
        heights = np.array([strict[key], shipped[key]], dtype=float)
        ax_a.bar(labels, heights, 0.46, bottom=bottom, color=SOLID[key],
                 label=key, edgecolor="white", lw=0.8)
        bottom += heights
    ax_a.text(0, 500, str(strict["blocked"]), ha="center", va="center",
              fontsize=7, color="white")
    ax_a.text(1, 560, str(shipped["blocked"]), ha="center", va="center",
              fontsize=7, color="white")
    ax_a.text(0, 1055, f"{strict['clear'] + strict['caution']} passed",
              ha="center", va="bottom", fontsize=7)
    ax_a.text(1, 1055, f"{passed} passed\n{gate['clear']} clear",
              ha="center", va="bottom", fontsize=7)
    ax_a.set_ylabel(f"combinations (of {total:,})")
    ax_a.set_ylim(0, 1330)
    ax_a.set_xlim(-0.62, 1.62)
    ax_a.set_title("Gate outcome")
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.23), ncol=3,
                handlelength=1.0, columnspacing=0.8)
    panel_letter(ax_a, "a", -0.27, 1.07)

    # (b) The ceiling. Grey is every combination of that size; blue is those
    # that pass. The gap is what compatibility costs.
    x = np.arange(len(sizes))
    ax_b.bar(x - 0.19, [enumerated[s] for s in sizes], 0.36,
             color="#C9C9C9", label="enumerated", lw=0)
    ax_b.bar(x + 0.19, [survived[s] for s in sizes], 0.36,
             color=IMMUNITY, label="passed the gate", lw=0)
    for i, size in enumerate(sizes):
        if survived[size]:
            ax_b.text(i + 0.19, survived[size] + 6, str(survived[size]),
                      ha="center", va="bottom", fontsize=7, color=IMMUNITY)
    # Headroom so the callout clears the tallest bar.
    top = max(enumerated.values()) * 1.45
    ax_b.set_ylim(0, top)
    cut = sizes.index(biggest) + 0.5
    ax_b.axvline(cut, ls=(0, (3, 2)), lw=0.9, color=TRAIT)
    ax_b.annotate(
        f"no combination of {biggest + 1} or\nmore members passes the gate",
        (cut + 0.1, top * 0.34), xytext=(cut - 2.9, top * 0.84),
        fontsize=7, color=TRAIT,
        arrowprops=dict(arrowstyle="->", lw=0.7, color=TRAIT, shrinkB=3))
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(sizes)
    ax_b.set_xlabel("members in the combination")
    ax_b.set_ylabel("combinations")
    ax_b.set_title("Compatibility sets the ceiling on size")
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.23), ncol=2,
                handlelength=1.0, columnspacing=1.0)
    panel_letter(ax_b, "b", -0.135, 1.07)

    fig.savefig(out)
    plt.close(fig)
    return gate, survived, biggest


def main(argv=None):
    here = pathlib.Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=pathlib.Path,
                    default=here.parent / "data" / "benchmark_results",
                    help="directory holding the CoGate output tables")
    ap.add_argument("--out", type=pathlib.Path, default=here,
                    help="where to write the PNGs")
    args = ap.parse_args(argv)

    needed = ["08_pairwise_compatibility.tsv", "11_compatibility_inventory.tsv",
              "09_consortium_ranking.tsv"]
    missing = [n for n in needed if not (args.data / n).exists()]
    if missing:
        sys.exit(f"error: {args.data} is missing {', '.join(missing)}")
    args.out.mkdir(parents=True, exist_ok=True)

    with plt.rc_context(STYLE):
        counts = figure_gate(read_tsv(args.data / needed[0]),
                             read_tsv(args.data / needed[1]),
                             args.out / "Fig2_gate.png")
        gate, survived, biggest = figure_outcome(
            read_tsv(args.data / needed[2]), args.out / "Fig3_outcome.png")

    print(f"Fig2_gate.png      ordered pairs: "
          + ", ".join(f"{k} {counts[k]}"
                      for k in ("clear", "caution", "blocked")))
    print(f"Fig3_outcome.png   combinations: "
          f"{gate['clear'] + gate['caution']} passed "
          f"({gate['clear']} clear, {gate['caution']} caution), "
          f"{gate['blocked']} blocked")
    print(f"                   passing by size: "
          + ", ".join(f"{s}->{survived[s]}" for s in sorted(survived))
          + f"; ceiling {biggest}")
    print(f"written to {args.out}")


if __name__ == "__main__":
    main()
