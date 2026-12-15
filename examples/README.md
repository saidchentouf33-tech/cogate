# Worked example

No dataset is bundled with this repository yet. This page is the shape of a run
and how to read what comes out; the numbers below are **illustrative, not
results**.

## Input

One annotation table per genome. Bakta TSV is the native format; GFF3 and any
table carrying gene, product, EC and KEGG columns also work.

```
data/
├── strain1.tsv
├── strain2.tsv
└── strain3.tsv
```

For the optional sequence-level step you also need the matching protein FASTA
(`strain1.faa`, …), which Bakta writes next to the `.tsv`.

## Run

```bash
# 1. score the genomes against both panels
python scripts/gene_assessment.py \
    -a data/*.tsv \
    --core panels/panel_core_compatibility.tsv \
    --objective panels/panel_objective_phosphate_pgpr.tsv \
    -o results

# 2. gate, then rank
python scripts/consortium_design.py -i results -o results/cereal --context cereal

# 3. optional: verify immunity from sequence, then re-gate
python scripts/immunity_crosscheck.py -i results --proteins data/
python scripts/consortium_design.py -i results -o results/cereal_seq \
    --context cereal --protection-override results/13_protection_override.tsv
```

Strain labels come from the file names unless you pass `--names`. With no
`--max-size`, every combination from pairs up to the full set is enumerated:
*n* genomes give 2ⁿ − *n* − 1 of them, and *n*(*n* − 1) ordered pairs.

## Reading the output

Start with **`08_pairwise_compatibility.tsv`**. One row per *ordered* pair, so
A → B and B → A are separate rows and may disagree:

| producer | target | verdict | countered | uncountered |
|---|---|---|---|---|
| strain A | strain B | clear | srfAA, fenA, bacA | – |
| strain B | strain A | blocked | srfAA, fenA | sboA, bacA |

Read it as: *which of the producer's antagonistic traits does the target have the immunity determinant
for?* A `blocked` row names the antagonistic trait that has no answer in the partner — that
is the gene that remains open, and the report names the direction it
matters in. How to resolve it is the reader's decision.

Then **`09_consortium_ranking.tsv`**. Every combination, sorted by gate status
first and objective score second, so nothing blocked can outrank anything clear.
Expect the gate to remove most combinations: that is the point, and a collection
whose best-scoring sets are all blocked is a normal and informative outcome
rather than a failure.

**`11_compatibility_inventory.tsv`** is where to look when a verdict surprises
you. It gives, per strain, each antagonistic trait and immunity row with its locus count and
its `confirmed` / `candidate` call, so any gate decision traces back to the
features that produced it.

**`07_panel_unmatched.tsv`** is the sanity check. Panel rows that matched nothing
in any genome usually mean an annotation problem rather than a real absence.

## A note on absences

Nothing here distinguishes "the gene is not present" from "the annotator did not
name it". For the objective panel that is usually tolerable. For immunity it is
not, because a missed immunity gene blocks a pair that would be fine — which is
what step 3 exists to catch. See
[docs/IMMUNITY_CROSSCHECK.md](../docs/IMMUNITY_CROSSCHECK.md).
