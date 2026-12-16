#!/usr/bin/env python3
"""
Two-stage consortium selection: a compatibility gate, then an objective ranking.

Stage 1 - the gate (core compatibility panel, mandatory).
    For every ordered pair of strains and every antagonistic system carried by the
    producer, the partner is checked for the cognate immunity determinant or a
    general resistance mechanism covering that antagonistic trait class. A partner with
    neither is predicted to be inhibited. A combination containing such a pair
    is blocked, not merely down-weighted: a set of strains that suppress each other
    is not a consortium, whatever its traits.

    Three outcomes per ordered pair:
      clear     every antagonistic trait the producer carries is protected in the partner
      caution   only low-weight traits are unprotected, or the antagonistic trait class has
                no documented immunity determinant, so protection cannot be
                decided from gene content
      blocked   a diagnostic antagonistic trait is unprotected in the partner

Stage 2 - the ranking (objective panel, user-supplied).
    Combinations that pass the gate are ranked on functional coverage,
    complementarity over the best single member, predicted cross-feeding and
    redundancy, under editable context weightings.

Outputs (into --outdir):
  08_pairwise_compatibility.tsv   directional, one row per ordered pair
  09_consortium_ranking.tsv       every combination, gated then ranked
  10_consortium_design_report.md  the shortlist, and what gene content left open

Usage
-----
    python scripts/consortium_design.py --indir results \
        --context cereal --outdir results/cereal

Context weightings apply to objective groups O1..O9 and should be edited to
match your own objective panel; see CONTEXT_WEIGHTS below.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

# Weights over objective groups. Keys must match group_id in the objective panel.
CONTEXT_WEIGHTS = {
    "cereal":   {"O1": 3.0, "O2": 2.5, "O3": 2.0, "O4": 0.5, "O5": 1.5, "O6": 1.5, "O7": 2.0, "O8": 2.0, "O9": 1.0},
    "maize":    {"O1": 3.0, "O2": 2.0, "O3": 2.5, "O4": 1.0, "O5": 1.5, "O6": 2.0, "O7": 2.0, "O8": 1.5, "O9": 1.0},
    "wheat":    {"O1": 3.0, "O2": 2.5, "O3": 1.5, "O4": 0.5, "O5": 1.5, "O6": 1.5, "O7": 2.0, "O8": 2.0, "O9": 1.0},
    "potato":   {"O1": 2.5, "O2": 2.0, "O3": 1.0, "O4": 2.5, "O5": 1.5, "O6": 1.5, "O7": 2.0, "O8": 1.5, "O9": 1.0},
    "balanced": {f"O{i}": 1.0 for i in range(1, 10)},
}

W_COVERAGE, W_COMPLEMENT, W_CROSSFEED = 0.55, 0.30, 0.15
SIZE_DEDUCTION = {2: 0.00, 3: 0.00, 4: 0.03, 5: 0.08, 6: 0.15}
GATE_ORDER = {"clear": 0, "caution": 1, "blocked": 2}


def read_tsv(path: Path) -> list[dict]:
    if not path.is_file():
        sys.exit(f"error: {path} not found - run gene_assessment.py first")
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def fnum(v, default=0.0) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--indir", default="results")
    p.add_argument("-o", "--outdir", default=None)
    p.add_argument("--context", default="cereal", choices=sorted(CONTEXT_WEIGHTS))
    p.add_argument("--min-size", type=int, default=2)
    p.add_argument("--max-size", type=int, default=0, help="0 = every size up to n")
    p.add_argument("--top", type=int, default=10)
    p.add_argument("--protection-override", default=None,
                   help="13_protection_override.tsv from immunity_crosscheck.py: "
                        "strain/class protections confirmed at sequence level")
    args = p.parse_args()

    indir = Path(args.indir)
    outdir = Path(args.outdir or args.indir)
    outdir.mkdir(parents=True, exist_ok=True)
    weights = CONTEXT_WEIGHTS[args.context]

    matrix = read_tsv(indir / "02_gene_presence_matrix.tsv")
    coverage = read_tsv(indir / "03_module_coverage.tsv")
    pathways = read_tsv(indir / "05_pathway_completeness.tsv")
    flags = read_tsv(indir / "06_safety_exclusion_flags.tsv")
    inventory = read_tsv(indir / "11_compatibility_inventory.tsv")

    strains = sorted({r["strain"] for r in coverage})
    if len(strains) < 2:
        sys.exit("error: need at least two strains")

    # ---- objective gene sets and coverage --------------------------------
    group_total: dict[str, float] = defaultdict(float)
    gene_weight: dict[tuple[str, str], float] = {}
    gene_set: dict[str, set[tuple[str, str]]] = {s: set() for s in strains}
    for row in matrix:
        if row.get("layer") != "O" or row["role"] == "negative" or row["gene"] in ("", "-"):
            continue
        gid, gene, wt = row["group_id"], row["gene"], fnum(row["weight"], 1.0)
        gene_weight[(gid, gene)] = wt
        group_total[gid] += wt
        for s in strains:
            if int(fnum(row.get(f"{s}_n"), 0)) > 0:
                gene_set[s].add((gid, gene))
    if not group_total:
        sys.exit("error: no objective-layer genes found; was an objective panel supplied?")

    single_cov = {(r["strain"], r["module_id"]): fnum(r["coverage_pct"]) / 100.0 for r in coverage}

    # ---- compatibility inventory -----------------------------------------
    traits: dict[str, list[dict]] = {s: [] for s in strains}
    protects: dict[str, set[str]] = {s: set() for s in strains}
    quench: dict[str, list[str]] = {s: [] for s in strains}
    signals: dict[str, set[str]] = {s: set() for s in strains}
    for r in inventory:
        s, role = r["strain"], r["role"]
        if role == "antagonism":
            traits[s].append({"gene": r["gene"], "class": r["system_class"],
                               "weight": fnum(r["weight"], 1.0),
                               "call": r.get("call", "confirmed"),
                               "known": r.get("immunity_known_for_class", "-")})
        elif role in {"immunity", "resistance"}:
            for c in (r["counters"] or "").split(","):
                c = c.strip()
                if c and c != "-":
                    protects[s].add(c)
        elif role == "quenching":
            quench[s].append(r["gene"])
        elif role == "signalling" and r["system_class"] not in ("", "-"):
            signals[s].add(r["system_class"])

    # sequence-level protections found by immunity_crosscheck.py. An immunity
    # gene the annotator left unnamed is invisible to the panel but real, so
    # these are added to what the annotation found, never subtracted from it.
    n_override = 0
    if args.protection_override:
        for r in read_tsv(Path(args.protection_override)):
            s_, c_ = r.get("strain", ""), r.get("system_class", "")
            if s_ in protects and c_ and c_ not in protects[s_]:
                protects[s_].add(c_)
                n_override += 1
        print(f"[consortium_design] {n_override} sequence-level protection(s) "
              f"added from {args.protection_override}", file=sys.stderr)

    exclusion: dict[str, list[str]] = defaultdict(list)
    for r in flags:
        if r.get("action") == "EXCLUDE_CHECK":
            exclusion[r["strain"]].append(r["gene"])

    # ---- directional gate -------------------------------------------------
    def assess(a: str, b: str) -> dict:
        """Can B live next to A?

        Four outcomes per trait, and only two of them set the status.

          protected    the target carries a determinant for this class
          unresolved   the class has no immunity determinant described in any
                       organism, so gene content cannot settle it either way
          unprotected  a confirmed trait the target has no determinant for
          candidate    the trait itself rests on one locus or on product text

        Candidates are reported but do not set the status. They are weak
        evidence that the system is present at all, and letting them decide
        would make `clear` unreachable in any diverse collection: a single
        loose match in one member would downgrade every pair it appears in,
        and the three statuses would collapse to two.
        """
        unprotected, unresolved, candidates, protected, worst = [], [], [], [], 0.0
        for trt in traits[a]:
            cls = trt["class"]
            if not cls or cls == "-":
                continue
            if cls in protects[b] or "*" in protects[b]:
                protected.append(trt["gene"])
            elif trt["call"] != "confirmed":
                candidates.append(trt["gene"])
            elif trt["known"] == "no":
                unresolved.append(trt["gene"])
            else:
                unprotected.append(trt["gene"])
                worst = max(worst, trt["weight"])
        status = ("blocked" if worst >= 3
                   else "caution" if (unprotected or unresolved) else "clear")
        notes = []
        if quench[a] and signals[b]:
            notes.append(f"{a} may quench {b} signalling ({','.join(quench[a])})")
        return {"unprotected": unprotected, "unresolved": unresolved,
                "candidates": candidates, "protected": protected,
                "status": status, "worst": worst, "notes": notes}

    pair_rows, pair_status = [], {}
    for a, b in itertools.permutations(strains, 2):
        r = assess(a, b)
        pair_status[(a, b)] = r["status"]
        pair_rows.append({
            "producer": a, "target": b, "status": r["status"],
            "unprotected_traits": ",".join(r["unprotected"]) or "-",
            "unresolved_traits": ",".join(r["unresolved"]) or "-",
            "candidate_traits": ",".join(r["candidates"]) or "-",
            "protected_traits": ",".join(r["protected"]) or "-",
            "max_unprotected_weight": f"{r['worst']:.0f}",
            "signal_interference": "; ".join(r["notes"]) or "-",
            "settled_by_gene_content": "no" if r["status"] != "clear" else "yes",
        })
    with open(outdir / "08_pairwise_compatibility.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pair_rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(pair_rows)

    # ---- cross-feeding ----------------------------------------------------
    needs: dict[str, set[str]] = {s: set() for s in strains}
    supplies: dict[str, set[str]] = {s: set() for s in strains}
    for r in pathways:
        pw = f"{r['module_id']}:{r['pathway']}"
        if r["call"] == "auxotroph_candidate":
            needs[r["strain"]].add(pw)
        elif r["call"] == "complete":
            supplies[r["strain"]].add(pw)

    # ---- combinations -----------------------------------------------------
    max_size = min(args.max_size if args.max_size > 0 else len(strains), len(strains))
    rows = []
    for size in range(max(2, args.min_size), max_size + 1):
        for combo in itertools.combinations(strains, size):
            blocked_pairs = [f"{a}->{b}" for a, b in itertools.permutations(combo, 2)
                             if pair_status[(a, b)] == "blocked"]
            caution_pairs = [f"{a}->{b}" for a, b in itertools.permutations(combo, 2)
                             if pair_status[(a, b)] == "caution"]
            excludes = sorted({g for s in combo for g in exclusion[s]})
            gate = "blocked" if (excludes or blocked_pairs) else ("caution" if caution_pairs else "clear")

            union: set[tuple[str, str]] = set()
            for s in combo:
                union |= gene_set[s]
            cov_num = cov_den = complement = 0.0
            for gid, total in group_total.items():
                mw = weights.get(gid, 1.0)
                if total <= 0 or mw <= 0:
                    continue
                ucov = sum(gene_weight[g] for g in union if g[0] == gid) / total
                best = max((single_cov.get((s, gid), 0.0) for s in combo), default=0.0)
                cov_num += mw * ucov; cov_den += mw
                complement += mw * max(0.0, ucov - best)
            cov = cov_num / cov_den if cov_den else 0.0
            complement = complement / cov_den if cov_den else 0.0

            jac = []
            for a, b in itertools.combinations(combo, 2):
                u = gene_set[a] | gene_set[b]
                jac.append(len(gene_set[a] & gene_set[b]) / len(u) if u else 0.0)
            redundancy = sum(jac) / len(jac) if jac else 0.0

            cf = 0
            for a in combo:
                others: set[str] = set()
                for b in combo:
                    if b != a:
                        others |= supplies[b]
                cf += len(needs[a] & others)
            cf_norm = min(1.0, cf / (3.0 * len(combo)))

            score = (W_COVERAGE * cov + W_COMPLEMENT * complement + W_CROSSFEED * cf_norm
                     - SIZE_DEDUCTION.get(len(combo), 0.2)
                     - 0.10 * max(0.0, redundancy - 0.7))

            rows.append({
                "consortium": "+".join(combo), "size": len(combo), "gate": gate,
                "blocked_pairs": ",".join(blocked_pairs) or "-",
                "caution_pairs": ",".join(caution_pairs) or "-",
                "safety_exclusion": ",".join(excludes) or "-",
                "objective_coverage": f"{cov:.3f}", "complementarity": f"{complement:.3f}",
                "crossfeeding_links": cf, "redundancy_mean_jaccard": f"{redundancy:.3f}",
                "objective_score": f"{score:.3f}",
                "recommendation": {"clear": "test",
                                   "caution": "resolve compatibility first",
                                   "blocked": "do not combine"}[gate],
            })

    rows.sort(key=lambda r: (GATE_ORDER[r["gate"]], -float(r["objective_score"])))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    fields = ["rank"] + [k for k in rows[0] if k != "rank"]
    with open(outdir / "09_consortium_ranking.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader(); w.writerows(rows)

    # ---- report -----------------------------------------------------------
    passing = [r for r in rows if r["gate"] != "blocked"]
    blocked = [r for r in rows if r["gate"] == "blocked"]
    L = [f"# Consortium shortlist - objective weighting: {args.context}", "",
         f"{len(strains)} strains, {len(rows)} combinations. "
         f"{len(passing)} passed the compatibility gate, {len(blocked)} were blocked.", "",
         "Stage 1 is a gate, not a score. A combination in which one member is predicted",
         "to inhibit another is not ranked on its traits, because those traits are not",
         "available to a consortium that does not hold together. Stage 2 ranks what passes.",
         "", "## Strains", "",
         "| strain | traits | protected against | quenchers | safety exclusion |",
         "|---|---|---|---|---|"]
    for s in strains:
        L.append(f"| {s} | {', '.join(w['gene'] for w in traits[s]) or '-'} "
                 f"| {', '.join(sorted(protects[s])) or '-'} "
                 f"| {', '.join(quench[s]) or '-'} "
                 f"| {'EXCLUDED: ' + ', '.join(exclusion[s]) if exclusion[s] else 'clear'} |")
    L += ["", f"## Top {min(args.top, len(passing))} combinations that passed the gate", "",
          "| rank | consortium | n | gate | coverage | complementarity | score |",
          "|---|---|---|---|---|---|---|"]
    for r in passing[:args.top]:
        L.append(f"| {r['rank']} | {r['consortium']} | {r['size']} | {r['gate']} | "
                 f"{r['objective_coverage']} | {r['complementarity']} | {r['objective_score']} |")
    if not passing:
        L.append("| - | no combination passed the gate | | | | | |")

    # ---- per-consortium: what gene content could not settle ---------------
    # This is the point of the pipeline. It names the genes and the direction
    # that remain open, and stops there. How to resolve them is the reader's
    # decision: their organisms, their conditions, their laboratory.
    pr = {(r["producer"], r["target"]): r for r in pair_rows}
    for r in passing[:min(3, len(passing))]:
        members = r["consortium"].split("+")
        L += ["", f"## Consortium {r['rank']} - unresolved by gene content", "",
              f"**{' + '.join(members)}**", "",
              f"objective coverage {r['objective_coverage']} · "
              f"{len(members) * (len(members) - 1)} ordered pairs"]
        open_rows, cand_rows, clear_rows = [], [], []
        for a in members:
            for b in members:
                if a == b:
                    continue
                row = pr.get((a, b))
                if not row:
                    continue
                if row["unresolved_traits"] != "-" or row["unprotected_traits"] != "-":
                    open_rows.append((a, b, row))
                elif row["candidate_traits"] != "-":
                    cand_rows.append((a, b, row))
                else:
                    clear_rows.append((a, b))
        L += ["", "### Open - a confirmed trait with no determinant in the partner", ""]
        if open_rows:
            L.append("| producer | target | trait | why it is open |")
            L.append("|---|---|---|---|")
            for a, b, row in open_rows:
                if row["unprotected_traits"] != "-":
                    L.append(f"| {a} | {b} | {row['unprotected_traits']} | "
                             f"the partner carries no determinant for this class |")
                if row["unresolved_traits"] != "-":
                    L.append(f"| {a} | {b} | {row['unresolved_traits']} | "
                             f"no immunity determinant is described for this class "
                             f"in any organism |")
        else:
            L.append("- none")
        L += ["", "### Weaker - the trait itself rests on thin evidence", ""]
        if cand_rows:
            L.append("| producer | target | trait |")
            L.append("|---|---|---|")
            for a, b, row in cand_rows:
                L.append(f"| {a} | {b} | {row['candidate_traits']} |")
            L.append("")
            L.append("Matched at a single locus, or by product text alone. The system "
                     "may not be present.")
        else:
            L.append("- none")
        if clear_rows:
            L += ["", "### Settled by gene content - nothing open", "",
                  "".join(f"- {a} -> {b}\n" for a, b in clear_rows).rstrip()]

    hi = [r for r in pair_rows if r["status"] == "blocked"]
    cau = [r for r in pair_rows if r["status"] == "caution"]
    L += ["", "## Predicted inhibition (blocked pairs)", ""]
    L += ([f"- {r['producer']} -> {r['target']}: unprotected {r['unprotected_traits']}" for r in hi]
          or ["- none: every antagonistic trait detected is protected in every partner"])
    L += ["", "## Pairs that gene content cannot resolve", ""]
    L += ([f"- {r['producer']} -> {r['target']}: unprotected {r['unprotected_traits']}, "
           f"unresolved {r['unresolved_traits']}" for r in cau] or ["- none"])
    L += ["", "## What this report is, and is not", "",
          "Every status above is read from gene content and nothing else. A",
          "biosynthetic cluster that is present may be silent under the conditions",
          "that matter, and an immunity determinant that is present may be",
          "insufficient at the concentration a partner reaches. The statuses are",
          "therefore statements about genomes, not about phenotypes.", "",
          "This report names the genes and the direction that remain open. It does",
          "not say how to resolve them: the organisms, the conditions and the",
          "methods are the reader's to choose.", ""]
    (outdir / "10_consortium_design_report.md").write_text("\n".join(L), encoding="utf-8")

    print(f"[consortium_design] {len(strains)} strains, {len(rows)} combinations ({args.context}); "
          f"gate: {len(passing)} passed, {len(blocked)} blocked -> {outdir}", file=sys.stderr)
    for r in passing[:5]:
        print(f"  #{r['rank']} {r['consortium']}\tgate={r['gate']}\tscore={r['objective_score']}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
