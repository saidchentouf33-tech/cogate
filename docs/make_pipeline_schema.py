#!/usr/bin/env python3
"""Draw the one-page schema of what CoGate reads, decides and writes.

Every rule and threshold on the page is the one in the scripts: the matching
order and the confirmed/candidate test from gene_assessment.py, the identity
and coverage cut-offs from immunity_crosscheck.py, and the four outcomes, the
status rule and the score from consortium_design.py. When one of those changes,
change it here too - the page is drawn, not generated, so nothing keeps them in
step automatically.

Two checks run before the figure is saved, and both print: no monospace line
may run past the box that holds it, and the gaps between the four bands must
stay equal, or the arrows stop looking like arrows between them.

    python3 docs/make_pipeline_schema.py
"""

import argparse
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

UNIT_PT = 595.44 / 100          # the page is 8.27 in across, drawn on 0-100
MONO = "DejaVu Sans Mono"
BG, EDGE = "#FDF6EC", "#E8873A"
IN, RULE, OUT = "#D3E6F5", "#FAEBC0", "#E6D9F0"
EC_IN, EC_PROC, EC_RULE, EC_OUT = "#4A7FA8", "#3D8C7C", "#D9A33C", "#8B6BA8"
# bottom, height of the four bands, top to bottom
BAND_INPUT, BAND_1 = (87.5, 7.3), (62.5, 22.3)
BAND_2, BAND_3 = (44.0, 15.7), (4.8, 36.5)


def mono_width(text, fontsize):
    """How far a monospace line runs, in page units. Advance is 0.602 em."""
    longest = max(len(line) for line in text.split("\n"))
    return longest * 0.602 * fontsize / UNIT_PT


def build():
    overflow = []
    plt.rcParams.update({"figure.dpi": 150, "savefig.dpi": 300,
                         "savefig.bbox": "tight", "font.size": 8,
                         "pdf.fonttype": 42})
    fig = plt.figure(figsize=(8.27, 11.69))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    def box(x, y, w, h, fc, ec, r=0.8, lw=1.0, ls="solid", z=2):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
            facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=z))

    def txt(x, y, s, fs=8, b=False, i=False, c="#1A1A1A", ha="left",
            va="center", fam=None, box_right=None):
        ax.text(x, y, s, fontsize=fs, fontweight="bold" if b else "normal",
                style="italic" if i else "normal", color=c, ha=ha, va=va,
                zorder=5, family=fam, linespacing=1.5)
        if fam == MONO and box_right:
            end = x + mono_width(s, fs)
            if end > box_right - 0.4:
                overflow.append((s.split("\n")[0][:40], round(end, 1), box_right))

    def arrow(x, y0, y1):
        ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>",
                     mutation_scale=11, lw=1.3, color="#8A8A8A", zorder=4))

    txt(50, 98.3, "CoGate — what goes in, what comes out, and every rule in between",
        fs=12, b=True, ha="center")
    txt(50, 96.4, "read top to bottom; each box names the file it writes",
        fs=8, i=True, c="#6B6B6B", ha="center")

    box(4, BAND_INPUT[0], 92, BAND_INPUT[1], BG, EDGE, lw=1.2, ls=(0, (5, 3)), z=1)
    txt(6, 93.6, "Input", fs=9, b=True, c=EC_IN)
    for x, w, title, sub in [
            (6.5, 27, "N annotated genomes", "one TSV per strain\nBakta / GFF3 / generic"),
            (36, 28, "panel_core_compatibility.tsv", "Group 1 · 74 rows · fixed\nnever edited by the user"),
            (66, 28, "panel_objective_*.tsv", "Group 2 · 166 rows · swappable\nwritten per application")]:
        box(x, 88.3, w, 4.6, IN, EC_IN, r=0.6)
        txt(x + w / 2, 91.6, title, fs=8, b=True, ha="center")
        txt(x + w / 2, 89.9, sub, fs=7, ha="center", c="#3A3A3A")
    arrow(50, 87.3, 85.2)

    box(4, BAND_1[0], 92, BAND_1[1], BG, EDGE, lw=1.2, ls=(0, (5, 3)), z=1)
    txt(6, 83.3, "Step 1   gene_assessment.py", fs=10, b=True, c=EC_PROC)
    txt(6, 81.5, "which panel rows does each genome carry?", fs=8, i=True, c="#6B6B6B")
    box(6.5, 74.0, 54, 6.8, RULE, EC_RULE, r=0.6)
    txt(8, 79.8, "Rule 1 · match each feature, best tier wins", fs=8, b=True)
    txt(8, 77.4, "gene symbol  >  EC number  >  KO id  >  product regex\n"
                 "      4             3            2            1",
        fs=7.5, fam=MONO, box_right=60.5)
    txt(8, 75.0, "the tier that matched is recorded with the hit", fs=7, i=True, c="#5A5A5A")
    box(6.5, 63.9, 54, 9.3, RULE, EC_RULE, r=0.6)
    txt(8, 72.0, "Rule 2 · confirmed, or only a candidate?", fs=8, b=True)
    txt(8, 69.2, "confirmed  ⇔  distinct loci ≥ min_loci\n"
                 "               and  tier ∈ {symbol, EC, KO}\n"
                 "candidate  ⇔  anything weaker", fs=7.5, fam=MONO, box_right=60.5)
    txt(8, 65.4, "min_loci sits in the panel file, one value per row:\n"
                 "2 for a biosynthetic operon · 3 for phenazine and for T6SS · "
                 "1 for a single-gene bacteriocin", fs=7, i=True, c="#5A5A5A")
    box(63, 64.3, 30, 16.3, OUT, EC_OUT, r=0.6)
    txt(64.5, 79.2, "Output", fs=8, b=True, c=EC_OUT)
    txt(64.5, 77.4, "01_gene_hits_long\n02_gene_presence_matrix\n03_module_coverage\n"
                    "04_trait_scores\n05_pathway_completeness\n06_safety_exclusion_flags\n"
                    "07_panel_unmatched\n11_compatibility_inventory",
        fs=7.3, fam=MONO, va="top", box_right=93)
    arrow(50, 62.3, 60.2)

    box(4, BAND_2[0], 92, BAND_2[1], BG, EDGE, lw=1.2, ls=(0, (5, 3)), z=1)
    txt(6, 58.2, "Step 2   immunity_crosscheck.py", fs=10, b=True, c=EC_PROC)
    txt(6, 56.4, "optional · needs DIAMOND or BLASTP · can only open a pair, never close one",
        fs=8, i=True, c="#6B6B6B")
    box(6.5, 45.8, 54, 9.4, RULE, EC_RULE, r=0.6)
    txt(8, 54.2, "Rule 3 · query with the producer's own immunity protein", fs=8, b=True)
    txt(8, 51.6, "hit  ⇔  identity ≥ 35 %  and  coverage ≥ 60 % of the query",
        fs=7.5, fam=MONO, box_right=60.5)
    txt(8, 49.4, "is the query found in the producer itself?", fs=7.5, b=True, c="#3A3A3A")
    txt(9.5, 47.9, "no   → undetermined — the method is blind here, so the target tells us nothing",
        fs=7, c="#3A3A3A")
    txt(9.5, 46.6, "yes  → look in the target:   found → protected    ·    not found → not_protected",
        fs=7, c="#3A3A3A")
    box(63, 45.8, 30, 9.4, OUT, EC_OUT, r=0.6)
    txt(64.5, 53.9, "Output", fs=8, b=True, c=EC_OUT)
    txt(64.5, 52.1, "12_immunity_crosscheck\n13_protection_override",
        fs=7.3, fam=MONO, va="top", box_right=93)
    txt(64.5, 48.2, "13 feeds back into Step 3", fs=7, i=True, c="#5A5A5A", va="top")
    arrow(50, 43.8, 41.7)

    box(4, BAND_3[0], 92, BAND_3[1], BG, EDGE, lw=1.2, ls=(0, (5, 3)), z=1)
    txt(6, 39.8, "Step 3   consortium_design.py", fs=10, b=True, c=EC_PROC)
    txt(6, 38.0, "the gate, then the ranking — in that order", fs=8, i=True, c="#6B6B6B")
    box(6.5, 27.2, 60, 9.6, RULE, EC_RULE, r=0.6)
    txt(8, 35.8, "Rule 4 · for each ordered pair A → B, and each class A encodes", fs=8, b=True)
    txt(8, 31.8, "B holds a determinant for it     → protected\n"
                 "A's own call is not confirmed    → candidate    (reported, not decisive)\n"
                 "the class has no determinant\n"
                 "   known in any organism         → unresolved\n"
                 "otherwise                        → unprotected  (keep its weight)",
        fs=7.5, fam=MONO, box_right=66.5)
    txt(8, 27.9, "90 ordered pairs for 10 strains — A→B is asked separately from B→A",
        fs=7, i=True, c="#5A5A5A")
    box(6.5, 20.8, 60, 5.6, RULE, EC_RULE, r=0.6)
    txt(8, 25.3, "Rule 5 · the pair's status", fs=8, b=True)
    txt(8, 22.7, "blocked  ⇔  highest unprotected weight ≥ 3\n"
                 "caution  ⇔  any unprotected, or any unresolved\n"
                 "clear    ⇔  neither", fs=7.5, fam=MONO, box_right=66.5)
    box(6.5, 14.8, 60, 5.2, RULE, EC_RULE, r=0.6)
    txt(8, 19.1, "Rule 6 · the combination", fs=8, b=True)
    txt(8, 16.7, "takes the worst status among its ordered pairs\n"
                 "removed outright if a member has a confirmed safety-exclusion determinant",
        fs=7.5, fam=MONO, box_right=66.5)
    box(6.5, 7.7, 60, 6.3, RULE, EC_RULE, r=0.6)
    txt(8, 13.1, "Rule 7 · the score — applied only to what survived Rule 6", fs=8, b=True)
    txt(8, 10.3, "score = 0.55·coverage + 0.30·complementarity + 0.15·cross-feeding\n"
                 "        − size deduction (4→0.03  5→0.08  6→0.15  7+→0.2)\n"
                 "        − 0.10 · max(0, mean pairwise Jaccard − 0.7)",
        fs=7.5, fam=MONO, box_right=66.5)
    box(69, 7.7, 24, 29.1, OUT, EC_OUT, r=0.6)
    txt(70.3, 35.4, "Output", fs=8, b=True, c=EC_OUT)
    txt(70.3, 33.6, "08_pairwise_\n    compatibility\n09_consortium_\n    ranking\n"
                    "10_consortium_\n    design_report.md",
        fs=7.3, fam=MONO, va="top", box_right=93)
    box(70.3, 8.4, 21.4, 15.2, "#F6D2CE", "#C0504D", r=0.6)
    txt(71.5, 22.2, "Sorted by", fs=8, b=True, c="#C0504D")
    txt(71.5, 20.4, "1. gate status\n      clear < caution < blocked\n\n2. then the score\n\n"
                    "no blocked combination\ncan ever outrank a clear one", fs=7.3, va="top")
    return fig, overflow


def main():
    here = pathlib.Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=pathlib.Path, default=here / "pipeline_schema.png")
    args = ap.parse_args()

    fig, overflow = build()
    fig.savefig(args.out)
    plt.close(fig)

    gaps = [round(BAND_INPUT[0] - sum(BAND_1), 2),
            round(BAND_1[0] - sum(BAND_2), 2),
            round(BAND_2[0] - sum(BAND_3), 2)]
    print("gaps between the bands:", gaps,
          "— equal" if max(gaps) - min(gaps) < 0.3 else "— UNEVEN, the arrows will look wrong")
    print("lines running past their box:",
          overflow if overflow else "none")
    print("written to", args.out)


if __name__ == "__main__":
    main()
