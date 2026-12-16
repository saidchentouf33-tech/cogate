#!/usr/bin/env python3
"""
Two-layer genome scoring for consortium design.

Layer 1, the core compatibility panel, is mandatory and the same for every
study: it decides whether a set of strains can coexist, and whether each strain
is safe to use as a product at all. Layer 2, the objective panel, is supplied by
the user and decides what the consortium is being selected for.

    genomes + core panel + objective panel  ->  trait tables

Outputs (into --outdir):
  01_gene_hits_long.tsv          every panel hit, with its layer and evidence
  02_gene_presence_matrix.tsv    panel gene x strain, copy number
  03_module_coverage.tsv         strain x objective group, weighted coverage
  04_trait_scores.tsv            strain x headline objective trait
  05_pathway_completeness.tsv    biosynthesis completeness (auxotrophy candidates)
  06_safety_exclusion_flags.tsv     C7 product gates and objective negative traits
  07_panel_unmatched.tsv         panel rows found in no genome (verify by HMM)
  11_compatibility_inventory.tsv per strain: traits, immunity, resistance,
                                 signalling, quenching, exploitation

Usage
-----
    python scripts/gene_assessment.py \
        --annotations results/04_annotation/*/*.tsv \
        --core panels/panel_core_compatibility.tsv \
        --objective panels/panel_objective_phosphate_pgpr.tsv \
        --outdir results

Swap --objective for your own file to apply the method to a different field;
--core is not meant to be swapped.

Evidence tiers, strongest first:
  symbol  exact gene-symbol or alias match
  ec      EC number match
  ko      KEGG orthology match
  product regex match on the product description -- reported as uncertain
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

EVIDENCE_RANK = {"symbol": 4, "ec": 3, "ko": 2, "product": 1}

COLUMN_ALIASES = {
    "locus_tag": ["locus_tag", "locus tag", "locustag", "id", "gene_id", "name"],
    "gene": ["gene", "gene_symbol", "symbol", "gene_name"],
    "product": ["product", "description", "function", "annotation", "product_name"],
    "dbxref": ["dbxrefs", "dbxref", "db_xref", "cross-references", "xrefs"],
    "ec": ["ec", "ec_number", "ec number", "ecnumber"],
    "contig": ["#sequence id", "sequence id", "sequence_id", "contig", "seqid", "chromosome"],
    "type": ["type", "feature", "ftype", "feature_type"],
    "start": ["start", "begin"],
    "stop": ["stop", "end"],
}


def norm(s: str) -> str:
    return (s or "").strip().strip('"').lower()


def split_list(value: str) -> list[str]:
    return [p.strip() for p in re.split(r"[,;|]\s*", value or "") if p.strip() and p.strip() != "-"]


# --------------------------------------------------------------------------- #
# panels
# --------------------------------------------------------------------------- #
class PanelRow:
    __slots__ = ("layer", "group_id", "group", "submodule", "gene", "aliases", "ec", "ko",
                 "regex", "role", "weight", "system_class", "counters", "notes", "symbols", "_rx",
                 "min_loci")

    def __init__(self, row: dict):
        def get(key: str, default: str = "") -> str:
            v = row.get(key)
            v = (v if isinstance(v, str) else default).strip()
            return "" if v == "-" else v

        self.layer = get("layer") or "O"
        self.group_id = get("group_id") or get("module_id")
        self.group = get("group") or get("module")
        self.submodule = get("submodule")
        self.gene = get("gene")
        self.aliases = split_list(get("aliases"))
        self.ec = get("ec")
        self.ko = get("ko")
        self.regex = get("product_regex")
        self.role = get("role", "function") or "function"
        try:
            self.weight = float(get("weight") or 1)
        except ValueError:
            self.weight = 1.0
        self.system_class = get("system_class")
        self.counters = split_list(get("counters"))
        try:
            self.min_loci = max(1, int(float(get("min_loci") or 1)))
        except ValueError:
            self.min_loci = 1
        self.notes = get("notes")
        self.symbols = {norm(s) for s in ([self.gene] + self.aliases) if s}
        self._rx = re.compile(self.regex, re.IGNORECASE) if self.regex else None

    @property
    def key(self) -> str:
        return f"{self.group_id}:{self.gene}" if self.gene else f"{self.group_id}:{self.submodule}"

    def match(self, gene: str, product: str, ecs: set[str], kos: set[str]) -> str | None:
        if gene and norm(gene) in self.symbols:
            return "symbol"
        if self.ec and self.ec in ecs:
            return "ec"
        if self.ko and self.ko in kos:
            return "ko"
        if self._rx and product and self._rx.search(product):
            return "product"
        return None


def load_panel(path: Path, default_layer: str) -> list[PanelRow]:
    with open(path, newline="", encoding="utf-8") as fh:
        lines = [l for l in fh if not l.startswith("#")]
    rows = []
    for r in csv.DictReader(lines, delimiter="\t"):
        pr = PanelRow(r)
        if not pr.group_id:
            continue
        if not pr.layer:
            pr.layer = default_layer
        rows.append(pr)
    if not rows:
        sys.exit(f"error: no usable rows in panel {path}")
    return rows


# --------------------------------------------------------------------------- #
# annotation parsing
# --------------------------------------------------------------------------- #
def map_columns(fieldnames: list[str]) -> dict[str, str]:
    lower = {norm(f): f for f in fieldnames if f}
    out = {}
    for canonical, candidates in COLUMN_ALIASES.items():
        for cand in candidates:
            if cand in lower:
                out[canonical] = lower[cand]
                break
    return out


def read_gff3(path: Path) -> list[dict]:
    feats = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("##FASTA"):
                    break
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = {}
            for kv in f[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k.strip().lower()] = v.strip()
            feats.append({
                "locus_tag": attrs.get("locus_tag") or attrs.get("id", ""),
                "gene": attrs.get("gene", ""), "product": attrs.get("product", ""),
                "dbxref": attrs.get("db_xref", "") + "," + attrs.get("dbxref", ""),
                "ec": attrs.get("ec_number", ""), "contig": f[0], "type": f[2],
            })
    return feats


class NoAnnotationColumns(Exception):
    """Raised when a table carries neither a gene nor a product column."""

    def __init__(self, path: Path, columns: list[str]):
        super().__init__(str(path))
        self.path, self.columns = path, columns


def read_table(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        raw = fh.readlines()
    header_idx = None
    for i, line in enumerate(raw):
        if line.startswith("#") and ("locus" in line.lower() or "sequence id" in line.lower()):
            header_idx = i
    if header_idx is not None:
        raw = [raw[header_idx].lstrip("#")] + raw[header_idx + 1:]
    lines = [l for l in raw if l.strip() and not l.startswith("#")]
    if not lines:
        return []
    delim = "\t" if lines[0].count("\t") >= lines[0].count(",") else ","
    reader = csv.DictReader(lines, delimiter=delim)
    cols = map_columns(reader.fieldnames or [])
    if "gene" not in cols and "product" not in cols:
        # Not an annotation table. Annotators write companion files beside the
        # main one - Bakta 1.12 alone writes <name>.hypotheticals.tsv and
        # <name>.inference.tsv - and a glob picks them all up. Signal rather
        # than exit, so the caller can skip them and carry on.
        raise NoAnnotationColumns(path, reader.fieldnames or [])
    return [{c: (row.get(col) or "").strip() for c, col in cols.items()} for row in reader]


def load_annotation(path: Path) -> list[dict]:
    return read_gff3(path) if path.suffix.lower() in {".gff", ".gff3"} else read_table(path)


# --------------------------------------------------------------------------- #
HEADLINE_TRAITS = [
    ("P_solubilization_Ca_P", "O1", ["gcd", "pqqC"]),
    ("P_mineralization", "O2", ["phoD", "phoX", "phoA"]),
    ("Phytase", "O2", ["appA", "phyC"]),
    ("N_fixation", "O3", ["nifH", "nifD", "nifK"]),
    ("K_mobilization", "O4", ["kdpA", "trkA", "kup"]),
    ("Siderophore", "O5", ["dhbA", "pvdA", "entA", "iucA", "desA", "pchA", "rhbA", "acsA"]),
    ("IAA_production", "O6", ["ipdC", "iaaM", "iaaH"]),
    ("ACC_deaminase", "O6", ["acdS"]),
    ("Biofilm_EPS", "O7", ["epsA", "tasA", "pgaA", "algD"]),
    ("Alkali_tolerance", "O8", ["mrpA", "nhaA"]),
    ("Desiccation_trehalose", "O8", ["otsA", "betA", "ectA"]),
    ("Spore_former", "O8", ["spo0A", "sigF"]),
]


def assess(core: list[PanelRow], objective: list[PanelRow],
           annotations: dict[str, list[dict]], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    strains = list(annotations)
    panel = core + objective
    by_key = {r.key: r for r in panel}

    hits: dict[tuple[str, str], list[dict]] = defaultdict(list)
    symbols_seen: dict[str, set[str]] = {s: set() for s in strains}

    for strain, feats in annotations.items():
        for f in feats:
            ftype = (f.get("type") or "").lower()
            if ftype and ftype not in {"cds", "gene", "rrna", "trna", "ncrna", "tmrna", "orf", "mrna"}:
                continue
            gene, product = f.get("gene", ""), f.get("product", "")
            parts = split_list((f.get("dbxref", "") or "") + "," + (f.get("ec", "") or ""))
            ecs = {p.split(":")[-1] for p in parts
                   if p.lower().startswith("ec:") or re.fullmatch(r"\d+\.[\d\-]+\.[\d\-]+\.[\d\-]+", p)}
            kos = {p.split(":")[-1] for p in parts
                   if re.match(r"^(ko|kegg):", p, re.IGNORECASE) or re.fullmatch(r"K\d{5}", p)}
            if gene:
                symbols_seen[strain].add(norm(gene))
            for row in panel:
                ev = row.match(gene, product, ecs, kos)
                if ev:
                    hits[(strain, row.key)].append({
                        "evidence": ev, "locus_tag": f.get("locus_tag", ""),
                        "gene": gene, "product": product, "contig": f.get("contig", ""),
                    })

    def present(strain: str, row: PanelRow) -> bool:
        return bool(hits.get((strain, row.key)))

    def best_ev(strain: str, row: PanelRow) -> str:
        fs = hits.get((strain, row.key), [])
        return max((f["evidence"] for f in fs), key=lambda e: EVIDENCE_RANK[e], default="-")

    # 01 ---------------------------------------------------------------------
    with open(outdir / "01_gene_hits_long.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "layer", "group_id", "group", "submodule", "panel_gene", "role",
                    "weight", "system_class", "evidence", "locus_tag", "annotated_gene",
                    "product", "contig"])
        for (strain, key), fs in sorted(hits.items()):
            r = by_key[key]
            for f in sorted(fs, key=lambda x: -EVIDENCE_RANK[x["evidence"]]):
                w.writerow([strain, r.layer, r.group_id, r.group, r.submodule, r.gene, r.role,
                            r.weight, r.system_class or "-", f["evidence"], f["locus_tag"],
                            f["gene"], f["product"], f["contig"]])

    # 02 ---------------------------------------------------------------------
    with open(outdir / "02_gene_presence_matrix.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["layer", "group_id", "group", "submodule", "gene", "role", "weight",
                    "system_class", "counters"]
                   + [f"{s}_n" for s in strains] + [f"{s}_evidence" for s in strains]
                   + ["n_strains", "pattern", "notes"])
        for r in panel:
            counts = [len(hits.get((s, r.key), [])) for s in strains]
            evs = [best_ev(s, r) for s in strains]
            w.writerow([r.layer, r.group_id, r.group, r.submodule, r.gene, r.role, r.weight,
                        r.system_class or "-", ",".join(r.counters) or "-"]
                       + counts + evs
                       + [sum(1 for c in counts if c),
                          "".join("1" if c else "0" for c in counts), r.notes])

    # 03 objective coverage --------------------------------------------------
    groups: dict[tuple[str, str], list[PanelRow]] = defaultdict(list)
    for r in objective:
        if r.role in {"negative"} or not r.gene:
            continue
        groups[(r.group_id, r.group)].append(r)
    with open(outdir / "03_module_coverage.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "module_id", "module", "genes_present", "genes_in_panel",
                    "weight_present", "weight_total", "coverage_pct"])
        for strain in strains:
            for (gid, gname), rows in sorted(groups.items()):
                got = [r for r in rows if present(strain, r)]
                wp, wt = sum(r.weight for r in got), sum(r.weight for r in rows)
                w.writerow([strain, gid, gname, len(got), len(rows), f"{wp:.1f}", f"{wt:.1f}",
                            f"{100*wp/wt:.1f}" if wt else "0.0"])

    # 04 headline traits -----------------------------------------------------
    with open(outdir / "04_trait_scores.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "trait", "module_id", "call", "genes_found", "best_evidence"])
        for strain in strains:
            for label, gid, keys in HEADLINE_TRAITS:
                found, best = [], "-"
                for r in objective:
                    if r.group_id != gid or r.gene not in keys or not present(strain, r):
                        continue
                    found.append(r.gene)
                    ev = best_ev(strain, r)
                    if EVIDENCE_RANK[ev] > EVIDENCE_RANK.get(best, 0):
                        best = ev
                call = "absent" if not found else ("present" if best == "symbol" else "check")
                w.writerow([strain, label, gid, call, ",".join(sorted(found)) or "-", best])

    # 05 pathway completeness ------------------------------------------------
    with open(outdir / "05_pathway_completeness.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "module_id", "submodule", "pathway", "symbols_total",
                    "symbols_present", "completeness_pct", "missing_symbols", "call"])
        for r in objective:
            if r.role != "biosynthesis" or not r.symbols:
                continue
            all_syms = [s for s in ([r.gene] + r.aliases) if s]
            for strain in strains:
                seen = symbols_seen[strain]
                got = [s for s in all_syms if norm(s) in seen]
                miss = [s for s in all_syms if norm(s) not in seen]
                pct = 100 * len(got) / len(all_syms) if all_syms else 0
                call = "complete" if pct >= 80 else ("partial" if pct >= 40 else "auxotroph_candidate")
                w.writerow([strain, r.group_id, r.submodule, r.gene, len(all_syms), len(got),
                            f"{pct:.0f}", ",".join(miss) or "-", call])

    # --- how strong is a call? -------------------------------------------
    # A panel row is matched by symbol, EC, KO or a product phrase. A single
    # loose product match is not a system: a biosynthetic operon or a secretion
    # machine has to show several of its own loci before it is called present.
    # min_loci comes from the panel, so the threshold is inspectable per row.
    def n_loci(strain: str, r: PanelRow) -> int:
        return len({f["locus_tag"] for f in hits.get((strain, r.key), []) if f["locus_tag"]}) \
               or len(hits.get((strain, r.key), []))

    def call_of(strain: str, r: PanelRow) -> str:
        fs = hits.get((strain, r.key), [])
        if not fs:
            return "absent"
        strong = best_ev(strain, r) in {"symbol", "ec", "ko"}
        return "confirmed" if (n_loci(strain, r) >= r.min_loci and strong) else "candidate"

    # 06 safety exclusion gates and negative traits -----------------------------
    with open(outdir / "06_safety_exclusion_flags.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "layer", "group_id", "submodule", "gene", "role", "weight",
                    "n_features", "n_loci", "call", "best_evidence", "example_product",
                    "action", "notes"])
        for strain in strains:
            for r in panel:
                if r.role not in {"gate", "negative"}:
                    continue
                fs = hits.get((strain, r.key), [])
                if not fs:
                    continue
                call = call_of(strain, r)
                action = ("EXCLUDE_CHECK" if (r.role == "gate" and r.weight >= 3
                                           and call == "confirmed") else "review")
                w.writerow([strain, r.layer, r.group_id, r.submodule, r.gene, r.role, r.weight,
                            len(fs), n_loci(strain, r), call, best_ev(strain, r),
                            fs[0]["product"][:90], action, r.notes])

    # 07 unmatched -----------------------------------------------------------
    with open(outdir / "07_panel_unmatched.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["layer", "group_id", "submodule", "gene", "role", "weight", "ec", "ko",
                    "product_regex", "notes"])
        for r in panel:
            if any(present(s, r) for s in strains):
                continue
            w.writerow([r.layer, r.group_id, r.submodule, r.gene, r.role, r.weight,
                        r.ec or "-", r.ko or "-", r.regex or "-", r.notes])

    # 11 compatibility inventory --------------------------------------------
    # One row per strain per compatibility element. consortium_design.py reads
    # this to build the directional producer -> target matrix.
    defended = {c for r in core for c in r.counters}
    with open(outdir / "11_compatibility_inventory.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "role", "group_id", "gene", "system_class", "counters",
                    "weight", "evidence", "n_loci", "min_loci", "call",
                    "immunity_known_for_class", "notes"])
        for strain in strains:
            for r in core:
                if r.role not in {"antagonism", "immunity", "resistance",
                                  "signalling", "quenching", "exploitation"}:
                    continue
                if not present(strain, r):
                    continue
                known = "-"
                if r.role == "antagonism" and r.system_class:
                    known = "yes" if r.system_class in defended else "no"
                w.writerow([strain, r.role, r.group_id, r.gene or r.submodule,
                            r.system_class or "-", ",".join(r.counters) or "-",
                            r.weight, best_ev(strain, r), n_loci(strain, r),
                            r.min_loci, call_of(strain, r), known, r.notes])

    n_hits = sum(len(v) for v in hits.values())
    print(f"[gene_assessment] {len(strains)} strain(s); core panel {len(core)} rows, "
          f"objective panel {len(objective)} rows; {n_hits} feature hits -> {outdir}", file=sys.stderr)
    for s in strains:
        off = sum(1 for r in core if r.role == "antagonism"
                  and present(s, r) and call_of(s, r) == "confirmed")
        cand = sum(1 for r in core if r.role == "antagonism"
                   and present(s, r) and call_of(s, r) == "candidate")
        imm = sum(1 for r in core if r.role in {"immunity", "resistance"} and present(s, r))
        obj = sum(1 for r in objective if present(s, r))
        print(f"  {s}\t{len(annotations[s])} features\t{obj} objective genes\t"
              f"{off} confirmed + {cand} candidate traits\t"
              f"{imm} immunity/resistance", file=sys.stderr)


def strain_name(path: Path) -> str:
    return re.sub(r"\.(tsv|csv|gff3?|txt)$", "", path.name, flags=re.IGNORECASE)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-a", "--annotations", nargs="+", required=True)
    p.add_argument("--names", nargs="*", default=None)
    p.add_argument("--core", default="panels/panel_core_compatibility.tsv",
                   help="mandatory compatibility panel; not meant to be swapped")
    p.add_argument("--objective", nargs="+",
                   default=["panels/panel_objective_phosphate_pgpr.tsv"],
                   help="one or more objective panels; replace these for your own field")
    p.add_argument("-o", "--outdir", default="results")
    args = p.parse_args()

    paths = [Path(a) for a in args.annotations]

    missing = [str(x) for x in paths if not x.is_file()]
    if missing:
        sys.exit(f"error: annotation file(s) not found: {', '.join(missing)}")
    if args.names and len(args.names) != len(paths):
        sys.exit("error: --names must match --annotations in number")
    names = args.names or [strain_name(x) for x in paths]
    if len(set(names)) != len(names):
        sys.exit(f"error: duplicate strain names: {names}")

    core_path = Path(args.core)
    if not core_path.is_file():
        sys.exit(f"error: core compatibility panel not found: {core_path}")
    core = load_panel(core_path, "C")
    objective: list[PanelRow] = []
    for op in args.objective:
        q = Path(op)
        if not q.is_file():
            sys.exit(f"error: objective panel not found: {q}")
        objective += load_panel(q, "O")

    annotations, skipped = {}, []
    for name, path in zip(names, paths):
        try:
            feats = load_annotation(path)
        except NoAnnotationColumns as exc:
            skipped.append(exc)
            continue
        if not feats:
            sys.exit(f"error: no features parsed from {path}")
        annotations[name] = feats

    if skipped:
        print(f"[gene_assessment] ignoring {len(skipped)} file(s) with no gene "
              f"or product column: " +
              ", ".join(sorted(x.path.name for x in skipped)[:4]) +
              (" ..." if len(skipped) > 4 else ""), file=sys.stderr)
    if not annotations:
        x = skipped[0]
        sys.exit(f"error: none of the inputs is an annotation table.\n"
                 f"       {x.path.name} has columns: {x.columns}")
    assess(core, objective, annotations, Path(args.outdir))


if __name__ == "__main__":
    main()
