# Benchmark results — ten public genomes

Every table here was produced by CoGate from ten complete, publicly available
soil and rhizosphere genomes. Nothing in this folder comes from an unpublished
strain. The accessions, and the command that fetches them, are in
`examples/benchmark_set.md` and `examples/fetch_benchmark_genomes.sh`.

These tables let you check the paper's numbers, or test a change to a panel,
without re-running the annotation step, which takes several hours. To reproduce
them from scratch:

```
bash examples/fetch_benchmark_genomes.sh   # ~6 min, needs curl
bash examples/run_benchmark.sh             # annotation dominates the runtime
```

## Provenance

| | |
|---|---|
| Genomes | 10 complete RefSeq assemblies (see `examples/benchmark_set.md`) |
| Annotation | Bakta v1.12.2, database v6.0, AMRFinderPlus database 2026-10-29.1 |
| Compatibility panel | `panels/panel_core_compatibility.tsv`, 74 rows |
| Objective panel | `panels/panel_objective_phosphate_pgpr.tsv`, 166 rows |
| Sequence cross-check | DIAMOND v2, 35% identity over 60% of the query |

## The tables

| File | Rows | What it holds |
|---|---|---|
| `01_gene_hits_long.tsv` | 19,332 | every feature matched to a panel row, with the locus tag and which evidence tier matched |
| `02_gene_presence_matrix.tsv` | panel rows | locus counts and evidence tier per strain, one column pair per strain |
| `03_module_coverage.tsv` | 100 | objective-panel module coverage per strain |
| `04_trait_scores.tsv` | 120 | aggregate trait scores per strain |
| `05_pathway_completeness.tsv` | 290 | pathway completeness, used for the cross-feeding term |
| `06_safety_exclusion_flags.tsv` | 54 | safety exclusion determinants found, with locus counts and the resulting action |
| `07_panel_unmatched.tsv` | — | panel rows that matched nothing in any genome |
| `08_pairwise_compatibility.tsv` | 90 | the directional gate: one row per ordered pair, with the status and the traits behind it |
| `09_consortium_ranking.tsv` | 1,013 | every multi-strain combination, its gate status and its score |
| `11_compatibility_inventory.tsv` | 194 | antagonistic traits and immunity determinants per strain, with confirmed/candidate calls |
| `12_immunity_crosscheck.tsv` | 216 | the sequence-level check: producer x target x class, with protected / not_protected / undetermined |
| `13_protection_override.tsv` | 49 | protections the sequence check added to those read from annotation |

## Headline numbers

- 90 ordered pairs: 47 clear, 29 caution, 14 blocked
- 1,013 combinations: 104 pass the gate (12 clear, 92 caution), 909 blocked
- Passing by size: 25 at two members, 36 at three, 29 at four, 12 at five, 2 at six, none at seven or more
- Without the sequence cross-check, 80 combinations pass; with it, 104
- *Bacillus cereus* ATCC 14579 is excluded on `nheA`, `hblA` and `cytK`, and appears in none of the 104

## Reuse

Released under the MIT licence with the rest of this repository. If you use
these tables, please cite the software (see `CITATION.cff`).
