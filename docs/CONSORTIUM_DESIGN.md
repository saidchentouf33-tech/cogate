# Genome-first consortium design

Decide which strains belong in one consortium **before** the bench work, from gene
content alone, and come out with a short list of combinations and a test plan for each.

The method has two layers, and they are not interchangeable.

| | panel | mandatory? | question |
|---|---|---|---|
| **Group 1** | `panels/panel_core_compatibility.tsv` | yes, always | Can these strains coexist? Is each one safe to use as a product? |
| **Group 2** | `resources/panel_objective_*.tsv` | you supply it | What is the consortium selected *for*? |

Group 1 runs as a **gate**. Group 2 runs as a **ranking**. A combination that fails
the gate is never ranked on its traits, because a set of strains that suppress each
other is not a consortium whatever its traits say.

To change the objective, see **[WRITING_AN_OBJECTIVE_PANEL.md](WRITING_AN_OBJECTIVE_PANEL.md)**.

---

## 1. Run it

```bash
# inside the pipeline
snakemake --profile profiles/local --cores 4 results/04_trait_scores.tsv

# standalone, on annotation files from anywhere
python scripts/gene_assessment.py \
    --annotations data/*.tsv \
    --core panels/panel_core_compatibility.tsv \
    --objective panels/panel_objective_phosphate_pgpr.tsv \
    --outdir results

python scripts/consortium_design.py \
    --indir results --context cereal --outdir results/cereal
```

Python ≥3.8, standard library only. No database, no network. Seconds on a laptop.
Bakta and Prokka tables, generic CSV and GFF3 are all accepted; columns are detected.

---

## 2. Group 1 — the compatibility gate

### Why a gate and not a deduction

A strain that inhibits its partners cannot be compensated for by good traits. The
antagonistic trait does not become less effective because the producer also solubilises
phosphate. So Group 1 produces a status, not a score contribution.

### The directional model

A antagonistic trait only matters if the partner is vulnerable to it. For each ordered pair
(producer → target) and each antagonistic system in the producer, the target is checked
for the **cognate immunity determinant** or a **general resistance mechanism**
covering that antagonistic trait class.

```
producer A carries antagonistic trait of class c
    target B has immunity or resistance covering c   ->  countered
    class c has no documented immunity determinant   ->  unresolved
    neither                                          ->  predicted inhibition
```

Per ordered pair:

| status | meaning |
|---|---|
| `clear` | every antagonistic trait the producer carries is countered in the partner |
| `caution` | only low-weight antagonistic traits uncountered, or the class has no known immunity, so gene content cannot decide |
| `blocked` | a diagnostic (weight 3) antagonistic trait is uncountered in the partner |

The `unresolved` category matters. For five classes in the shipped panel —
difficidin, pyrrolnitrin, lytic enzymes, prophages and tailocins — no cognate
immunity determinant is documented that a partner would be expected to carry.
Those are reported as unresolved rather than as predicted inhibition, because
absence of a known immunity gene is not evidence of susceptibility.

### Group 1 contents

| group | role | contents |
|---|---|---|
| C1 | antagonistic | lipopeptides, lanthipeptides, class II bacteriocins, colicins, microcins, tailocins, DAPG, pyoluteorin, phenazine, pyrrolnitrin, bacilysin, difficidin, HCN, T6SS, CDI, lytic enzymes, prophage |
| C2 | cognate immunity | `spaI`/`spaFEG`, `nisI`, `albF`, `sunI`, `plnI`, `pedB`, `cei`, `mcjD`, `tsi`/`tai`, `cdiI`, `swrC`, `bceAB`, `phlE`, `bacG`, `mexGHI`, `cioAB` |
| C3 | general resistance | RND, MFS and ABC efflux, oxidative defence — each restricted to the classes for which efflux-mediated tolerance is documented |
| C4 | signalling | AHL, peptide, AI-2 and DSF quorum sensing |
| C5 | signal interference | lactonases, acylases, oxidoreductases — a quencher silences a partner's regulated traits without inhibiting growth |
| C6 | exploitation | siderophore piracy, public-good consumption, nutrient competition |
| C7 | safety exclusion gate | enterotoxins, emetic toxin, T3SS, maceration enzymes, phytotoxins, gall formation, hemolysins, mobile elements |
| C8 | identity and quality | 16S, housekeeping markers, assembly completeness |

A C7 hit of weight 3 excludes every combination containing that strain. Confirm with
dedicated virulence and resistance tools before accepting or discarding a strain on
symbol matching alone.

---

## 3. Group 2 — the objective ranking

Combinations that pass the gate are scored:

```
score = 0.55·coverage + 0.30·complementarity + 0.15·cross-feeding
        − size deduction − 0.10·max(0, redundancy − 0.7)
```

- **coverage** — context-weighted mean of union coverage across objective groups
- **complementarity** — weighted mean gain in union coverage over the best single
  member. Zero when the extra members add nothing the best strain already does,
  which is the trap of a consortium assembled by single-trait screening
- **cross-feeding** — count of (member is auxotrophy candidate, another member
  completes that pathway)
- **redundancy** — mean pairwise Jaccard of member functional gene sets
- **size deduction** — 0 for two or three members, 0.03 for four, 0.08 for five,
  0.15 for six

Ranking is by gate first, then score: every `clear` combination appears above every
`caution` one, and both above `blocked`.

---

## 4. The tables

| file | one row per | use it to |
|---|---|---|
| `01_gene_hits_long.tsv` | feature hit | trace any call to a locus tag |
| `02_gene_presence_matrix.tsv` | panel gene | presence/absence with copy number, evidence tier, layer |
| `03_module_coverage.tsv` | strain × objective group | the heat-map table |
| `04_trait_scores.tsv` | strain × headline trait | `present` / `check` / `absent` |
| `05_pathway_completeness.tsv` | strain × pathway | auxotrophy candidates |
| `06_safety_exclusion_flags.tsv` | strain × gate hit | product excludes and negative traits |
| `07_panel_unmatched.tsv` | panel gene | the HMM/BLAST to-do list |
| `11_compatibility_inventory.tsv` | strain × compatibility element | antagonistic traits, immunity, resistance, quenchers |
| `08_pairwise_compatibility.tsv` | **ordered** pair | who inhibits whom, and which antagonistic trait |
| `09_consortium_ranking.tsv` | combination | gate status then objective score |
| `10_consortium_design_report.md` | — | the shortlist, and what gene content left open |

---

## 5. Reading the result

1. **`06_safety_exclusion_flags.tsv`, action `EXCLUDE_CHECK`** — settles the question before
   any trait does.
2. **`08_pairwise_compatibility.tsv`, status `blocked`** — these pairs are why most
   combinations fail. Note the direction: A→B blocked does not imply B→A.
3. **`08_...`, status `caution`** — where gene content ran out, because it
   cannot resolve them.
4. **`09_consortium_ranking.tsv`** — top of the `clear` block is where to start.
5. **`03_module_coverage.tsv`** — where the whole set is thin, which tells you what
   the collection is missing rather than which combination is best.

---

## 6. What the genome cannot tell you

| limit | consequence |
|---|---|
| presence ≠ expression | a antagonistic trait cluster may be silent under your conditions |
| immunity is predicted, not measured | a gate status is a statement about genomes, not about phenotypes |
| the immunity catalogue is incomplete | five antagonistic trait classes have no documented cognate immunity; those pairs are `caution` by construction |
| panels are curated and finite | `07_panel_unmatched.tsv` is where to look before concluding absence |
| weights are judgement | run a sensitivity analysis before acting on a ranking |

The intended use is to decide what goes on the first plate, in what order.
