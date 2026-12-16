# A public benchmark set

Ten complete, publicly available soil and rhizosphere genomes, chosen so that a
run exercises every part of the pipeline: antagonistic trait-rich producers, defenceless
targets, near-sibling pairs, a class with no documented immunity, and a strain
that the safety exclusion gate should refuse outright.

Nothing here is ours. Every accession is RefSeq, every assembly is complete, and
anyone can reproduce a run from scratch.

Ten strains give **1,013 multi-strain combinations and 90 ordered pairs** — far
past what anyone screens by hand, which is the point.

| # | strain | accession | Mb | what it is there to test |
|---|---|---|---|---|
| 1 | *Bacillus velezensis* FZB42 | `GCF_000015785.2` | 3.9 | the reference PGPR; expected to be the richest antagonistic trait genome in the set, with its own immunity |
| 2 | *Bacillus amyloliquefaciens* DSM 7 | `GCF_000196735.1` | 4.0 | close relative of 1 with an overlapping repertoire — near-sibling mutual immunity, and the redundancy deduction |
| 3 | *Bacillus subtilis* subsp. *subtilis* 168 | `GCF_000009045.1` | 4.2 | same lineage, weaker repertoire (168 is *sfp*-deficient) — should give asymmetric pairs against 1 and 2 |
| 4 | *Pseudomonas protegens* Pf-5 | `GCF_000012265.1` | 7.1 | the biocontrol reference; the Pseudomonas suite — DAPG, pyoluteorin, pyrrolnitrin, HCN — plus a T6SS |
| 5 | *Pseudomonas protegens* CHA0 | `GCF_900560965.1` | 6.9 | near-identical to 4; the clearest redundancy case in the set |
| 6 | *Pseudomonas* [*fluorescens*] SBW25 | `GCF_931907645.1` | 6.7 | rhizosphere coloniser without the antibiotic suite — a likely target rather than a producer |
| 7 | *Pseudomonas putida* KT2440 | `GCF_045571375.1` | 6.2 | soil generalist, T6SS but no DAPG — partial protection |
| 8 | *Bacillus cereus* ATCC 14579 | `GCF_006094295.1` | 5.4 | **positive control for the safety gate**: the enterotoxin determinants the C7 rows exist to catch. It should be excluded out of every combination |
| 9 | *Paenibacillus polymyxa* E681 | `GCF_014706575.1` | 5.4 | polymyxin and fusaricidin — antagonistic trait chemistry outside both suites above, so a good test of the `unresolved` path |
| 10 | *Azotobacter vinelandii* DJ | `GCF_036687375.1` | 5.4 | nitrogen fixation for the objective panel, few antagonistic traits — expect a universal target |

The "what it is there to test" column is an expectation from the literature, not
a result. Whether these genomes actually carry what they are reputed to carry is
exactly what the run decides, and disagreements are informative.

## Fetch and annotate

```bash
bash examples/fetch_benchmark_genomes.sh data/
```

Or run the whole thing — fetch, annotate, score, gate — in one go:

```bash
bash examples/run_benchmark.sh benchmark /path/to/bakta-db 8
```

That downloads the ten genomic FASTAs. Then annotate each one with
[Bakta](https://github.com/oschwengers/bakta) — **do not** use the NCBI
annotation instead. The panel's product patterns and locus thresholds were
built against Bakta's naming, and PGAP phrases differ enough to change calls.
Bakta also writes the `.faa` that the sequence-level cross-check needs.

```bash
for f in data/*.fna; do
    bakta --db "$BAKTA_DB" --output "data/$(basename "$f" .fna)" \
          --prefix "$(basename "$f" .fna)" --threads 8 "$f"
done
```

Then run the pipeline as in [README.md](README.md).

## A note on versions

Accessions are current RefSeq as of December 2026. RefSeq re-assembles and
re-annotates, so a version suffix may advance — `GCF_000015785.2` becoming
`.3`. Record the exact accession *and* the Bakta version and database version
you used, because all three change what the panel matches.
