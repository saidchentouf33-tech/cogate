#!/usr/bin/env python3
"""
Sequence-level cross-check of the compatibility gate.

The gate in consortium_design.py decides whether a target strain is protected
against a producer's antagonistic trait by looking for immunity genes in the target's
*annotation*. Immunity determinants are small, fast-evolving proteins, and they
are exactly the class of gene an annotator is most likely to leave as
"hypothetical protein". An immunity gene that exists but was never named is
invisible to the gate, and the pair is blocked for no biological reason.

This script re-asks the same question from the protein sequences, and it asks it
in the way that actually matters:

    take the PRODUCER's own immunity protein for a antagonistic trait class, and search the
    TARGET's proteome with it.

Two things follow from using the producer's own sequence as the query rather
than a generic reference.

1.  Positive control. A strain that makes a toxin must survive it, so its own
    immunity protein has to be somewhere in its proteome. If the query cannot
    be found in the producer itself, the method is blind to that determinant
    and its absence in the target means nothing. That case is reported as
    `undetermined`, not as `not_protected`. The gate cannot currently tell those
    two situations apart and calls both of them "no immunity".

2.  Variant specificity. Immunity is matched to the particular toxin variant a
    producer makes. A target carrying a protein 90% identical to *this
    producer's* immunity protein is good evidence that it survives *this
    producer*. A distant homologue of some reference immunity protein is not.

Outputs (into --outdir, default: the input directory)
  12_immunity_crosscheck.tsv   one row per producer x target x antagonistic trait class
  13_protection_override.tsv   strain / class pairs to add to the gate, which
                               consortium_design.py reads with
                               --protection-override

Requires a protein aligner on PATH: diamond (preferred) or blastp. Everything
else in this pipeline is standard library only; this step is the one exception
and it is optional.

Usage
-----
    python scripts/immunity_crosscheck.py -i results --proteins proteins/ \
        --core panels/panel_core_compatibility.tsv

--proteins takes a directory of <strain>.faa files, or explicit pairs:
    --proteins strain1=path/strain1.faa strain2=path/strain2.faa
Bakta writes the .faa alongside the .tsv; the header's first token must be the
locus tag, which is Bakta's default.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

# A hit is accepted as the same determinant above these thresholds. They are
# deliberately permissive: immunity proteins are short and diverge fast, so a
# strict cut-off reintroduces the false negatives this script exists to remove.
# Raise them if you would rather under-call protection than over-call it.
DEFAULT_IDENTITY = 35.0
DEFAULT_COVERAGE = 60.0


def read_tsv(path: Path) -> list[dict]:
    if not path.is_file():
        sys.exit(f"error: {path} not found - run gene_assessment.py first")
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")),
                                   delimiter="\t"))


def split_list(value: str) -> list[str]:
    import re
    return [p.strip() for p in re.split(r"[,;|]\s*", value or "")
            if p.strip() and p.strip() != "-"]


def read_fasta(path: Path) -> dict[str, str]:
    """locus tag (first token of the header) -> sequence."""
    seqs, name, buf = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0] if len(line) > 1 else "", []
            elif name is not None:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def pick_engine(requested: str) -> tuple[str, str]:
    if requested in ("diamond", "blastp"):
        exe = shutil.which(requested)
        if not exe:
            sys.exit(f"error: --engine {requested} requested but not on PATH")
        return requested, exe
    for name in ("diamond", "blastp"):
        exe = shutil.which(name)
        if exe:
            return name, exe
    sys.exit(
        "error: no protein aligner found. Install one of:\n"
        "  conda install -c bioconda diamond    (preferred, fast)\n"
        "  conda install -c bioconda blast\n"
        "  apt-get install ncbi-blast+\n"
        "This is the only step in the pipeline that needs an external tool."
    )


def align(engine: str, exe: str, query_fa: Path, subject_fa: Path,
          workdir: Path) -> list[dict]:
    """Return hits as dicts: query, subject, identity, length, bitscore."""
    cols = "qseqid sseqid pident length qlen slen bitscore evalue"
    out = workdir / "hits.tsv"
    if engine == "diamond":
        db = workdir / "subject.dmnd"
        subprocess.run([exe, "makedb", "--in", str(subject_fa), "-d", str(db),
                        "--quiet"], check=True)
        subprocess.run([exe, "blastp", "-q", str(query_fa), "-d", str(db),
                        "-o", str(out), "--outfmt", "6", *cols.split(),
                        "--max-target-seqs", "5", "--quiet",
                        "--evalue", "1e-3"], check=True)
    else:
        subprocess.run([exe, "-query", str(query_fa), "-subject", str(subject_fa),
                        "-outfmt", f"6 {cols}", "-out", str(out),
                        "-max_hsps", "1", "-evalue", "1e-3"], check=True)
    hits = []
    if out.is_file():
        with open(out, encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 8:
                    continue
                hits.append({"query": f[0], "subject": f[1],
                             "identity": float(f[2]), "length": int(f[3]),
                             "qlen": int(f[4]), "bitscore": float(f[6])})
    return hits


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--indir", default="results",
                   help="directory holding the gene_assessment.py output")
    p.add_argument("-o", "--outdir", default=None)
    p.add_argument("--core", default="panels/panel_core_compatibility.tsv")
    p.add_argument("--proteins", nargs="+", required=True,
                   help="a directory of <strain>.faa files, or strain=path pairs")
    p.add_argument("--min-identity", type=float, default=DEFAULT_IDENTITY)
    p.add_argument("--min-coverage", type=float, default=DEFAULT_COVERAGE)
    p.add_argument("--engine", default="auto", choices=["auto", "diamond", "blastp"])
    args = p.parse_args()

    indir = Path(args.indir)
    outdir = Path(args.outdir or args.indir)
    outdir.mkdir(parents=True, exist_ok=True)
    engine, exe = pick_engine(args.engine)

    inventory = read_tsv(indir / "11_compatibility_inventory.tsv")
    hits_long = read_tsv(indir / "01_gene_hits_long.tsv")
    strains = sorted({r["strain"] for r in inventory})
    if len(strains) < 2:
        sys.exit("error: need at least two strains")

    # ---- protein files -------------------------------------------------
    faa: dict[str, Path] = {}
    if len(args.proteins) == 1 and Path(args.proteins[0]).is_dir():
        d = Path(args.proteins[0])
        for s in strains:
            for pat in (f"{s}.faa", f"{s}.fasta", f"{s}*.faa"):
                found = sorted(d.glob(pat))
                if found:
                    faa[s] = found[0]
                    break
    else:
        for item in args.proteins:
            if "=" not in item:
                sys.exit(f"error: expected strain=path, got {item!r}")
            s, path = item.split("=", 1)
            faa[s] = Path(path)
    missing = [s for s in strains if s not in faa or not faa[s].is_file()]
    if missing:
        sys.exit("error: no protein FASTA for: " + ", ".join(missing) +
                 "\nBakta writes <sample>.faa next to the .tsv you annotated.")
    proteomes = {s: read_fasta(faa[s]) for s in strains}

    # ---- panel: which immunity rows counter which antagonistic trait class ----------
    counters_of: dict[str, set[str]] = defaultdict(set)   # gene -> classes
    classes_with_immunity: set[str] = set()
    for r in read_tsv(Path(args.core)):
        role = (r.get("role") or "").strip()
        gene = (r.get("gene") or "").strip()
        if role in {"immunity", "resistance"} and gene:
            cs = set(split_list(r.get("counters", "")))
            counters_of[gene] |= cs
            classes_with_immunity |= cs

    # ---- where each panel gene was found, per strain ---------------------
    loci: dict[tuple[str, str], list[str]] = defaultdict(list)
    for r in hits_long:
        lt = (r.get("locus_tag") or "").strip()
        if lt:
            loci[(r["strain"], r["panel_gene"])].append(lt)

    # ---- confirmed traits, and immunity rows present, per strain --------
    traits: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    immunity_genes: dict[str, list[str]] = defaultdict(list)
    for r in inventory:
        s, role = r["strain"], r["role"]
        if role == "antagonism" and r.get("call") == "confirmed" \
                and r["system_class"] not in ("", "-"):
            traits[s][r["system_class"]].append(r["gene"])
        elif role in {"immunity", "resistance"}:
            immunity_genes[s].append(r["gene"])

    # ---- build the queries: the producer's own immunity proteins ---------
    rows, override = [], []
    workroot = Path(tempfile.mkdtemp(prefix="immcross_"))
    n_align = 0

    for producer in strains:
        for cls, wgenes in sorted(traits[producer].items()):
            # which of the producer's immunity rows cover this antagonistic trait class?
            own = [g for g in immunity_genes[producer] if cls in counters_of.get(g, set())]
            query_seqs: dict[str, str] = {}
            for g in own:
                for lt in loci.get((producer, g), []):
                    seq = proteomes[producer].get(lt)
                    if seq:
                        query_seqs[f"{producer}|{g}|{lt}"] = seq

            if not query_seqs:
                # positive control failed, or no immunity is described at all
                reason = ("no immunity determinant is described for this class"
                          if cls not in classes_with_immunity else
                          "the producer's own immunity for this class was not "
                          "detected, so absence in a target is uninformative")
                for target in strains:
                    if target == producer:
                        continue
                    rows.append({
                        "producer": producer, "target": target, "antagonism_class": cls,
                        "producer_traits": ",".join(sorted(wgenes)),
                        "query_immunity_gene": "-", "query_locus": "-",
                        "best_hit_in_target": "-", "identity_pct": "-",
                        "coverage_pct": "-", "bitscore": "-",
                        "call": "undetermined", "note": reason})
                continue

            qfa = workroot / f"q_{producer}_{cls}.faa"
            qfa.write_text("".join(f">{k}\n{v}\n" for k, v in query_seqs.items()),
                           encoding="utf-8")

            for target in strains:
                if target == producer:
                    continue
                wd = workroot / f"{producer}_{cls}_{target}"
                wd.mkdir(parents=True, exist_ok=True)
                sfa = wd / "subject.faa"
                sfa.write_text("".join(f">{k}\n{v}\n"
                                       for k, v in proteomes[target].items()),
                               encoding="utf-8")
                best = None
                for h in align(engine, exe, qfa, sfa, wd):
                    cov = 100.0 * h["length"] / max(h["qlen"], 1)
                    if best is None or h["bitscore"] > best[0]["bitscore"]:
                        best = (h, cov)
                n_align += 1

                if best is None:
                    rows.append({
                        "producer": producer, "target": target, "antagonism_class": cls,
                        "producer_traits": ",".join(sorted(wgenes)),
                        "query_immunity_gene": ",".join(sorted(own)),
                        "query_locus": ",".join(sorted(query_seqs)),
                        "best_hit_in_target": "-", "identity_pct": "0.0",
                        "coverage_pct": "0.0", "bitscore": "0",
                        "call": "not_protected",
                        "note": "no alignment above the e-value cut-off"})
                    continue

                h, cov = best
                ok = h["identity"] >= args.min_identity and cov >= args.min_coverage
                qgene = h["query"].split("|")[1] if "|" in h["query"] else h["query"]
                rows.append({
                    "producer": producer, "target": target, "antagonism_class": cls,
                    "producer_traits": ",".join(sorted(wgenes)),
                    "query_immunity_gene": qgene,
                    "query_locus": h["query"].split("|")[-1],
                    "best_hit_in_target": h["subject"],
                    "identity_pct": f"{h['identity']:.1f}",
                    "coverage_pct": f"{cov:.1f}",
                    "bitscore": f"{h['bitscore']:.0f}",
                    "call": "protected" if ok else "not_protected",
                    "note": "" if ok else
                            f"below the {args.min_identity:.0f}% identity / "
                            f"{args.min_coverage:.0f}% coverage threshold"})
                if ok:
                    override.append({"strain": target, "system_class": cls,
                                     "evidence": f"{h['identity']:.1f}% id to "
                                                 f"{producer} {qgene}",
                                     "locus": h["subject"]})

    # ---- write ----------------------------------------------------------
    cols = ["producer", "target", "antagonism_class", "producer_traits",
            "query_immunity_gene", "query_locus", "best_hit_in_target",
            "identity_pct", "coverage_pct", "bitscore", "call", "note"]
    with open(outdir / "12_immunity_crosscheck.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["producer"], r["target"],
                                             r["antagonism_class"])):
            w.writerow(r)

    seen = set()
    with open(outdir / "13_protection_override.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["strain", "system_class", "evidence", "locus"])
        for o in sorted(override, key=lambda o: (o["strain"], o["system_class"])):
            key = (o["strain"], o["system_class"])
            if key in seen:
                continue
            seen.add(key)
            w.writerow([o["strain"], o["system_class"], o["evidence"], o["locus"]])

    n = len(rows)
    prot = sum(1 for r in rows if r["call"] == "protected")
    und = sum(1 for r in rows if r["call"] == "undetermined")
    print(f"[immunity_crosscheck] engine {engine}; {len(strains)} strains, "
          f"{n_align} searches, {n} producer x target x class rows", file=sys.stderr)
    print(f"  protected {prot}  not_protected {n - prot - und}  "
          f"undetermined {und}", file=sys.stderr)
    print(f"  {len(seen)} strain/class protections to add to the gate "
          f"-> 13_protection_override.tsv", file=sys.stderr)
    if und:
        print("  note: 'undetermined' means the producer's own immunity for that "
              "class was not found either, so the target tells us nothing",
              file=sys.stderr)


if __name__ == "__main__":
    main()
