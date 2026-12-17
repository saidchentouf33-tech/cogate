#!/usr/bin/env python3
"""Draw the result figures of the CoGate paper from the benchmark tables.

Reads the tables in data/benchmark_results/ and writes three PNGs next to this
script. Every number is counted from the tables, so a change to a panel shows
up in the figures after a re-run. The one exception is the two counterfactual
bars of Supplementary Figure S1, which no table holds; the command that
produces each is given beside it in figure_outcome().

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
from matplotlib.patches import Rectangle, Patch, FancyBboxPatch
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

STATUS = {"clear": "#4F8FC0", "caution": "#E8C25A", "blocked": "#B03A2E"}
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
    statuses = {(r["producer"], r["target"]): r["status"] for r in pairs}
    counts = collections.Counter(r["status"] for r in pairs)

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
                    else STATUS[statuses[(producer, target)]])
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
        handles=[Patch(facecolor=STATUS[k], label=f"{k} ({counts[k]})")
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


def figure_outcome(ranking, pairs, out):
    """Supplementary Figure S1 - what the gate returns, and the ceiling on size.

    Panels (a) and (b) each put the shipped run beside a counterfactual one.
    A counterfactual cannot be read off the shipped tables, so the two sets of
    three numbers below are the only hard-coded values in this file; the
    command that produced each one is given with it, and the shipped bar
    beside it is counted from the tables, so a mismatch is visible.

    The ceiling in (c) is not read off the bars either: it is computed from the
    blocked ordered pairs, so the annotation cannot drift from the table.
    """
    # (a) What the gate returns when a single-locus candidate is allowed to
    # set the status, which makes "clear" unreachable. Produced by re-running
    # consortium_design.py with call_of() in gene_assessment.py returning
    # "confirmed" for every match.
    CANDIDATES_DECIDE = {"clear": 0, "caution": 49, "blocked": 964}
    # (b) What the gate returns from annotation alone. Produced by re-running
    # consortium_design.py over the same tables without --protection-override.
    ANNOTATION_ONLY = {"clear": 11, "caution": 69, "blocked": 933}

    blockers = {r["producer"] for r in pairs if r["status"] == "blocked"}
    members = sorted({s for r in ranking for s in r["consortium"].split("+")})
    innocent = [m for m in members if m not in blockers]
    gate = collections.Counter(r["gate"] for r in ranking)
    shipped = {k: gate[k] for k in ("clear", "caution", "blocked")}
    passed = gate["clear"] + gate["caution"]
    total = len(ranking)
    recovered = passed - (ANNOTATION_ONLY["clear"] + ANNOTATION_ONLY["caution"])

    enumerated = collections.Counter(int(r["size"]) for r in ranking)
    survived = collections.Counter(int(r["size"]) for r in ranking
                                   if r["gate"] != "blocked")
    sizes = sorted(enumerated)
    biggest = max(s for s in sizes if survived[s]) if survived else 0

    fig = plt.figure(figsize=(7.1, 5.0))
    ax_a = fig.add_axes([0.085, 0.655, 0.255, 0.285])
    ax_b = fig.add_axes([0.600, 0.655, 0.255, 0.285])
    ax_c = fig.add_axes([0.085, 0.165, 0.865, 0.290])

    def stacked(ax, left, right, labels, title, notes):
        bottom = np.zeros(2)
        for key in ("clear", "caution", "blocked"):
            heights = np.array([left[key], right[key]], dtype=float)
            ax.bar(labels, heights, 0.46, bottom=bottom, color=SOLID[key],
                   label=key, edgecolor="white", lw=0.8)
            bottom += heights
        for i, col in enumerate((left, right)):
            ax.text(i, col["blocked"] / 2 + (total - col["blocked"]),
                    str(col["blocked"]), ha="center", va="center",
                    fontsize=7, color="white")
            ax.text(i, 1055, notes[i], ha="center", va="bottom", fontsize=7)
        ax.set_ylabel(f"combinations (of {total:,})")
        ax.set_ylim(0, 1330)
        ax.set_xlim(-0.62, 1.62)
        ax.set_title(title)

    # (a) The calling rule: how much of the result rests on not letting a
    # candidate decide.
    stacked(ax_a, CANDIDATES_DECIDE, shipped,
            ["candidates\ndecide", "candidates\nreported"],
            "Gate outcome",
            [f"{CANDIDATES_DECIDE['clear'] + CANDIDATES_DECIDE['caution']}"
             " passed",
             f"{passed} passed\n{gate['clear']} clear"])
    panel_letter(ax_a, "a", -0.30, 1.07)

    # (b) The sequence-level check: what annotation alone would have missed.
    stacked(ax_b, ANNOTATION_ONLY, shipped,
            ["annotation\nonly", "with sequence\ncross-check"],
            f"The sequence check recovers {recovered} combinations",
            [f"{ANNOTATION_ONLY['clear'] + ANNOTATION_ONLY['caution']} passed"
             f"\n{ANNOTATION_ONLY['clear']} clear",
             f"{passed} passed\n{gate['clear']} clear"])
    panel_letter(ax_b, "b", -0.30, 1.07)

    fig.legend(*ax_a.get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(0.5, 0.585), ncol=3, handlelength=1.0,
               columnspacing=0.8)

    # (c) The ceiling. Grey is every combination of that size; blue is those
    # that pass. The gap is what compatibility costs.
    x = np.arange(len(sizes))
    ax_c.bar(x - 0.19, [enumerated[s] for s in sizes], 0.36,
             color="#C9C9C9", label="all possible combinations", lw=0)
    ax_c.bar(x + 0.19, [survived[s] for s in sizes], 0.36,
             color=IMMUNITY, label="no blocked pair inside", lw=0)
    for i, size in enumerate(sizes):
        if survived[size]:
            ax_c.text(i + 0.19, survived[size] + 6, str(survived[size]),
                      ha="center", va="bottom", fontsize=7, color=IMMUNITY)
    # Headroom so the callout clears the tallest bar.
    top = max(enumerated.values()) * 1.85
    ax_c.set_ylim(0, top)
    cut = sizes.index(biggest) + 0.5
    ax_c.axvline(cut, ls=(0, (3, 2)), lw=0.9, color=TRAIT)
    ax_c.annotate(
        f"{len(innocent)} strains block no one, and are\n"
        f"the largest set with no blocked pair;\n"
        f"a {biggest + 1}th member has to be one of\n"
        f"the {len(blockers)} that do block",
        (cut + 0.08, top * 0.22), xytext=(-0.45, top * 0.99),
        fontsize=7, color=TRAIT, ha="left", va="top",
        arrowprops=dict(arrowstyle="->", lw=0.7, color=TRAIT, shrinkB=3))
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(sizes)
    ax_c.set_xlabel("members in the combination")
    ax_c.set_ylabel("combinations")
    ax_c.set_title("Compatibility sets the ceiling on size")
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2,
                handlelength=1.0, columnspacing=1.0)
    panel_letter(ax_c, "c", -0.071, 1.07)

    fig.savefig(out)
    plt.close(fig)
    return gate, survived, biggest, recovered


# --------------------------------------------------------------------------
# Figure 4 is drawn as labelled panels rather than axes: pastel fills with a
# darker edge of the same hue, which is how this journal draws schematics.
# --------------------------------------------------------------------------
PANEL_BG, PANEL_EDGE = "#FDF6EC", "#E8873A"
STATUS_FILL = {"clear": ("#D6EBC9", "#5E9E48"),
                "caution": ("#FAEBC0", "#D9A33C"),
                "blocked": ("#F6D2CE", "#C0504D")}
# One colour per evidence class, dark to light in the order a reader should
# worry about them.
EVIDENCE = {"unprotected": ("#F6D2CE", "#C0504D"),
            "unresolved": ("#FADFC0", "#E0801F"),
            "candidate": ("#FAEBC0", "#D9A33C"),
            "protected": ("#D6EBC9", "#5E9E48")}
# Gram-negative, Paenibacillus, Bacillus: three families, three hues.
GENUS_FILL = {"gram_negative": ("#D3E6F5", "#4A7FA8"),
              "pseudomonas": ("#CFE9E3", "#3D8C7C"),
              "gram_positive": ("#F0DCE8", "#9C5E88")}
# Species and strain kept apart so the species can be set in italics, as the
# nomenclature requires, while the strain designation stays roman. The genus is
# abbreviated to its initial: written out, a four-member row needs 109 units of
# a 96-unit panel.
BINOMIAL = {
    "Bsubtilis_168": ("B. subtilis", "168"),
    "Bvelezensis_FZB42": ("B. velezensis", "FZB42"),
    "Bamyloliquefaciens_DSM7": ("B. amyloliquefaciens", "DSM 7"),
    "Bcereus_ATCC14579": ("B. cereus", "ATCC 14579"),
    "Ppolymyxa_E681": ("P. polymyxa", "E681"),
    "Pprotegens_CHA0": ("P. protegens", "CHA0"),
    "Pprotegens_Pf5": ("P. protegens", "Pf-5"),
    "Pfluorescens_SBW25": ("P. fluorescens", "SBW25"),
    "Pputida_KT2440": ("P. putida", "KT2440"),
    "Avinelandii_DJ": ("A. vinelandii", "DJ"),
}
SHOWN_RANKS = (1, 2, 4, 12, 13, 17)
SHOWN_PAIRS = [("Avinelandii_DJ", "Ppolymyxa_E681"),
               ("Ppolymyxa_E681", "Avinelandii_DJ"),
               ("Pprotegens_CHA0", "Ppolymyxa_E681"),
               ("Bvelezensis_FZB42", "Ppolymyxa_E681"),
               ("Bsubtilis_168", "Pputida_KT2440")]


def _genus_colour(strain):
    if strain.startswith("Avinelandii"):
        return GENUS_FILL["gram_negative"]
    if strain.startswith("Ppolymyxa"):
        return GENUS_FILL["gram_positive"]
    return GENUS_FILL["pseudomonas" if strain.startswith("P") else "gram_positive"]


def _box(ax, x, y, w, h, fc, ec, lw=0.9, ls="solid", r=0.012, z=2):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=z))


def _chip(ax, x, y, text, fc, ec, h=2.5, fs=7, italic=False, bold=False):
    """A rounded label whose width follows its text. Returns that width."""
    w = len(text) * 0.92 + 2.1
    _box(ax, x, y - h / 2, w, h, fc, ec, lw=0.8, r=0.9, z=3)
    ax.text(x + w / 2, y, text, ha="center", va="center", fontsize=fs, zorder=4,
            style="italic" if italic else "normal",
            weight="bold" if bold else "normal")
    return w


def _strain_chip(ax, x, y, strain, h=2.5, fs=7):
    """Species in italics, strain designation roman, in one rounded label."""
    species, designation = BINOMIAL[strain]
    fc, ec = _genus_colour(strain)
    w = (len(species) + 1 + len(designation)) * 0.92 + 2.1
    _box(ax, x, y - h / 2, w, h, fc, ec, lw=0.8, r=0.9, z=3)
    # Each word becomes its own mathtext run, joined by ordinary spaces: a
    # space inside one run is a mathtext space and renders too wide.
    label = " ".join(r"$\it{%s}$" % w for w in species.split()) + " " + designation
    ax.text(x + w / 2, y, label, ha="center", va="center", fontsize=fs, zorder=4)
    return w


def figure_ranking(ranking, pairs, out):
    """Fig. 3 - the ranking the gate produces, and the genes behind it."""
    by_rank = {int(r["rank"]): r for r in ranking if int(r["rank"]) in SHOWN_RANKS}
    by_pair = {(r["producer"], r["target"]): r for r in pairs}

    fig = plt.figure(figsize=(7.1, 5.75))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # ---- (a) the ranked list -------------------------------------------
    _box(ax, 2, 54.0, 96, 43.5, PANEL_BG, PANEL_EDGE, lw=1.2, ls=(0, (5, 3)),
         r=0.015, z=1)
    ax.text(2.2, 98.4, "(a)", fontsize=10, weight="bold", va="bottom")
    ax.text(7.0, 98.4, "Ranking after the gate: coverage never promotes a "
            "combination past a cleaner one", fontsize=9, va="bottom")
    ax.text(7.0, 95.2, "every combination shown passes; the gate status is "
            "decided before the score is read",
            fontsize=7.5, style="italic", color="#6B6B6B", va="bottom")
    for label, x in (("rank", 4.0), ("bacteria strain", 8.0), ("gate", 83.0)):
        ax.text(x, 92.0, label, fontsize=7, color="#6B6B6B", va="center")
    ax.text(96.5, 92.0, "coverage", fontsize=7, color="#6B6B6B",
            va="center", ha="right")

    y = 87.0
    for rank in SHOWN_RANKS:
        row = by_rank[rank]
        ax.text(5.2, y, f"#{rank}", fontsize=8, weight="bold",
                ha="center", va="center")
        x = 8.0
        for member in row["consortium"].split("+"):
            x += _strain_chip(ax, x, y, member) + 0.8
        _chip(ax, 83.0, y, row["gate"], *STATUS_FILL[row["gate"]],
              h=2.6, bold=True)
        coverage = float(row["objective_coverage"])
        ax.text(96.5, y, f"{coverage:.3f}", fontsize=8, va="center", ha="right",
                weight="bold", color=STATUS_FILL[row["gate"]][1])
        # Extra room between the clear block and the caution block, so the
        # boundary below has somewhere to sit.
        y -= 8.0 if rank == 12 else 5.4

    ax.plot([4.5, 95.5], [67.6, 67.6], ls=(0, (4, 2.5)), lw=1.0,
            color=PANEL_EDGE, zorder=5)
    ax.text(5.0, 66.4, "below the line: higher coverage, but the gate is not "
            "clear", fontsize=7, color="#A8571A", va="top")

    # ---- (b) the gene evidence -----------------------------------------
    _box(ax, 2, 3.0, 96, 46, PANEL_BG, PANEL_EDGE, lw=1.2, ls=(0, (5, 3)),
         r=0.015, z=1)
    ax.text(2.2, 50.2, "(b)", fontsize=10, weight="bold", va="bottom")
    ax.text(7.0, 50.2, "The gene evidence behind each status, for one ordered "
            "pair at a time", fontsize=9, va="bottom")
    y = 42.0
    for producer, target in SHOWN_PAIRS:
        row = by_pair[(producer, target)]
        w = _strain_chip(ax, 5.0, y, producer)
        ax.annotate("", xy=(5.0 + w + 4.2, y), xytext=(5.0 + w + 0.6, y),
                    arrowprops=dict(arrowstyle="-|>", lw=1.0, color="#8A8A8A"))
        _strain_chip(ax, 5.0 + w + 5.0, y, target)
        _chip(ax, 48.0, y, row["status"], *STATUS_FILL[row["status"]],
              h=2.6, bold=True)
        x = 58.5
        for kind, column in (("unprotected", "unprotected_traits"),
                             ("unresolved", "unresolved_traits"),
                             ("candidate", "candidate_traits"),
                             ("protected", "protected_traits")):
            value = row[column]
            if not value or value == "-":
                continue
            for gene in (g.strip() for g in value.split(",")):
                if not gene:
                    continue
                if x > 92:
                    x, y = 58.5, y - 3.0
                x += _chip(ax, x, y, gene, *EVIDENCE[kind],
                           h=2.4, fs=7, italic=True) + 0.8
        y -= 6.0

    ax.text(5.0, 8.5, "gene evidence", fontsize=7, color="#6B6B6B",
            va="center")
    legend = ((9.5, (("unprotected", "unprotected - no determinant in the target"),
                      ("unresolved", "unresolved - none described in any organism"))),
              (6.3, (("candidate", "candidate - the trait rests on thin evidence"),
                      ("protected", "protected - the target carries the determinant"))))
    for row_y, entries in legend:
        x = 22.0
        for kind, label in entries:
            _box(ax, x, row_y, 2.0, 1.8, *EVIDENCE[kind], lw=0.8, r=0.5, z=3)
            ax.text(x + 2.8, row_y + 0.9, label, fontsize=6.8, va="center")
            x += 38.0

    fig.savefig(out)
    plt.close(fig)
    return by_rank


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
        ranking = read_tsv(args.data / needed[2])
        pairs = read_tsv(args.data / needed[0])
        gate, survived, biggest, recovered = figure_outcome(
            ranking, pairs, args.out / "FigS1_outcome.png")
        shown = figure_ranking(ranking, pairs,
                               args.out / "Fig3_ranking.png")

    print(f"Fig2_gate.png      ordered pairs: "
          + ", ".join(f"{k} {counts[k]}"
                      for k in ("clear", "caution", "blocked")))
    print(f"FigS1_outcome.png  combinations: "
          f"{gate['clear'] + gate['caution']} passed "
          f"({gate['clear']} clear, {gate['caution']} caution), "
          f"{gate['blocked']} blocked")
    print(f"                   sequence cross-check recovered {recovered} "
          f"of the {gate['clear'] + gate['caution']} passing combinations")
    print(f"                   passing by size: "
          + ", ".join(f"{s}->{survived[s]}" for s in sorted(survived))
          + f"; ceiling {biggest}")
    best = shown[max(k for k in shown if shown[k]["gate"] == "caution")]
    print(f"Fig3_ranking.png   best caution combination shown: rank "
          f"{best['rank']}, coverage {float(best['objective_coverage']):.3f} "
          f"- above every clear one")
    print(f"written to {args.out}")


if __name__ == "__main__":
    main()
