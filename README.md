# CoGate

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25239425.svg)](https://doi.org/10.5281/zenodo.25239425)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Compatibility gating for genome-guided design of bacterial consortia.**

Pick bacterial consortia from annotated genomes by asking whether the members
can tolerate each other **before** asking whether they are any good.

Screening isolates one at a time measures traits. It cannot measure the thing
that decides whether a consortium exists at all: a strain can lead on every trait
and still suppress every partner you pair it with. That only shows up in
co-culture, months later. This pipeline reads draft genomes and answers the
question first, in seconds.

---

## The idea in one picture

![The CoGate architecture](docs/architecture.png)

*Group 1 is the same for everyone and cannot be skipped. Group 2 is yours.
A combination that fails the gate is removed from the ranking, not scored
down — a set of strains that suppress one another is not a poor consortium,
it is not a consortium.*

Two layers, because compatibility and function are not comparable quantities
and must not be averaged into one score. If the members kill each other there
is no consortium, whatever their traits.

---

## Why the gate is directional

Inhibition runs from a producer to a target. Whether the target cares depends
on whether *it* carries the matching immunity determinant. So `A -> B` and
`B -> A` are different questions with different answers:

| producer | target | status | protected in the target | unprotected |
|---|---|---|---|---|
| strain A | strain B | **clear**   | srfAA, fenA, bacA | – |
| strain B | strain A | **blocked** | srfAA, fenA       | **sboA, bacA** |

*(illustrative)* Here A carries subtilosin and bacilysin immunity and B does
not, so B survives next to A while A does not survive next to B. A symmetric
"compatible / incompatible" score cannot express this, and it changes the bench
work: an asymmetric pair poses a question about one direction only, and the
report names which direction and which gene.

Three statuses per ordered pair:

- **clear** – every antagonistic trait the producer carries is protected in the partner
- **caution** – only low-weight antagonistic traits are unprotected, or the antagonistic trait class has
  no documented immunity determinant anywhere, so protection cannot be decided
  from gene content
- **blocked** – a diagnostic antagonistic trait is unprotected

---

## A system is not a gene

Annotation text is written for people and is full of names that collide. Taken
at face value, a single symbol or product match will call antagonistic traits and virulence
determinants that are not there. These are the collisions this panel is built to
survive — every one of them is an ordinary feature of ordinary bacterial
genomes:

| naive row | what it can match | what that actually is |
|---|---|---|
| `lysM` | CwlO, LytC, FlgJ, major autolysin | the cell's own peptidoglycan turnover |
| `prophage` | phage tail, terminase, integrase | remnants, present in every genome |
| `cea` | "Colicin V **production** protein", "Colicin **import** protein" | an accessory membrane protein and an uptake function |
| `mcjA` | `mccA` | a cystathionine beta-synthase |
| `dfnA` | `baeR` | a two-component response regulator |
| `rpcA` | `prtN`, `prtR` | pyocin regulators, no tail genes present |
| `phzA` | `phzF` alone | PhzF-family isomerases occur without a phenazine cluster |
| `spaS` | "Subtilin **regulatory** protein" | the regulator, no structural gene |
| `hrcC` | FliP, HrpA, HrpB | flagellar export and ATP-dependent RNA helicases |
| `cfa` | cyclopropane fatty acyl phospholipid synthase | a housekeeping membrane enzyme |

The first two are not thresholded but removed outright: secreted lytic enzymes
and prophage cannot be told apart from housekeeping turnover and genomic
remnants in annotation text at all, so the panel does not carry them. Confirm
prophage with a dedicated tool instead.

In a trait table a bad call is a wrong cell. In a gate it is not cosmetic: a
false antagonistic trait call removes a strain from every combination it appears in, so the
whole result can collapse to "nothing is compatible" without anything being
biologically wrong.

So calls are made at the level of the **system**, not the gene. Every antagonistic
and safety exclusion row declares a `min_loci` threshold — 2 for a biosynthetic
operon, 3 for phenazine and for a T6SS, 1 for the genuinely single-gene
bacteriocins — and the match must come from a gene symbol, EC number or KEGG
orthology identifier rather than a product phrase alone. Anything weaker is a
`candidate`, and a candidate yields *caution*, never *blocked*. The thresholds
live in the panel file, not in the code, so you can inspect and change them.

---

## Sequence-level cross-check

Annotation errors in a gate are not symmetric — a false antagonistic trait *and* a missed
immunity both push the same way, toward blocking. Immunity determinants are the
most likely thing to be missed: they are short, fast-evolving proteins that
annotators routinely leave as `hypothetical protein`.

`immunity_crosscheck.py` re-asks the question from protein sequences, using the
**producer's own immunity protein as the query** against the target's proteome.
That framing buys two things a generic reference database cannot:

1. **A positive control.** A strain that makes a toxin must survive it, so its
   own immunity protein has to be in its proteome. If the query cannot be found
   in the producer itself, the method is blind to that determinant and its
   absence in the target means nothing. That is reported as `undetermined`
   rather than `not_protected` — a distinction the annotation pass cannot make.
2. **Variant specificity.** Immunity is matched to the particular toxin variant
   a producer makes. A target carrying a protein 90% identical to *this
   producer's* immunity protein is good evidence it survives *this producer*.

Protections confirmed this way are written to `13_protection_override.tsv` and
fed back into the gate with `--protection-override`. They are only ever **added**
to what the annotation found, never subtracted.

---

## Install

```bash
git clone https://github.com/saidchentouf33-tech/cogate.git
cd cogate
python cogate.py version          # check the install and the panels
```

Python 3.8+ and nothing else. The compatibility gate and the ranking use the
**standard library only** — no database, no network, no install step. The
optional sequence-level cross-check is the single part that needs an external
aligner (`diamond`, preferred, or `blastp`).

## Run

```bash
# 1. score the genomes against both panels
python cogate.py assess -a data/*.tsv -o results

# 2. gate every combination, then rank the survivors
python cogate.py design -i results -o results/cereal --context cereal

# 3. optional: verify immunity at sequence level, then re-gate
python cogate.py crosscheck -i results --proteins proteins/
python cogate.py design -i results -o results/cereal_seq \
    --context cereal --protection-override results/13_protection_override.tsv
```

Input is one annotation table per genome in [Bakta](https://github.com/oschwengers/bakta)
TSV format; GFF3 and any table with gene, product, EC and KEGG columns also
work. Step 3 additionally needs Bakta's `.faa` protein files.

## Output

| file | what it holds |
|---|---|
| `01_gene_hits_long.tsv` | every panel hit, with evidence tier and locus tag |
| `02_gene_presence_matrix.tsv` | genes × strains |
| `03_module_coverage.tsv` | weighted coverage per objective module |
| `04_trait_scores.tsv` | per-strain objective scores |
| `05_pathway_completeness.tsv` | completeness → auxotrophy → cross-feeding |
| `06_safety_exclusion_flags.tsv` | safety gates and negative traits |
| `07_panel_unmatched.tsv` | panel rows nothing matched — check your annotation |
| `11_compatibility_inventory.tsv` | antagonistic traits, immunity, and the confirmed/candidate call |
| `08_pairwise_compatibility.tsv` | **the directional matrix, one row per ordered pair** |
| `09_consortium_ranking.tsv` | every combination, gated then ranked |
| `10_consortium_design_report.md` | the shortlist, and what gene content left open |
| `12_immunity_crosscheck.tsv` | sequence-level protection, per producer × target × class |
| `13_protection_override.tsv` | protections to feed back into the gate |

## Data

Everything needed to reproduce the published results is in this repository, and
free to download and reuse under the MIT licence.

| What | Where |
|---|---|
| Compatibility panel, 74 rows | `panels/panel_core_compatibility.tsv` |
| Objective panel (phosphate / PGPR), 166 rows | `panels/panel_objective_phosphate_pgpr.tsv` |
| Ten-genome benchmark: accessions and fetch script | `examples/benchmark_set.md`, `examples/fetch_benchmark_genomes.sh` |
| Benchmark results, all twelve output tables | `data/benchmark_results/` |
| Code that draws the paper's result figures | `figures/make_paper_figures.py` |
| One-page schema of the whole pipeline | `docs/pipeline_schema.png` |

The panels are plain tab-separated files. Open them in a spreadsheet, edit a
weight, add a row for a system your organisms use, and pass the file back with
`--panel` or `--objective`. Nothing is compiled in.

`docs/pipeline_schema.png` puts every rule and threshold in the pipeline on one
page: what each script reads, what it decides and what it writes. Print it
beside the code. `docs/make_pipeline_schema.py` redraws it.

`figures/make_paper_figures.py` redraws Figures 2 and 3 of the paper straight
from those tables. Every number in them is counted at draw time rather than
typed in, so editing a panel and re-running the pipeline updates the figures
too. It needs only matplotlib and numpy:

```
python3 figures/make_paper_figures.py
```

`data/benchmark_results/` holds the output of a full run over ten complete
public genomes, so the numbers in the paper can be checked, and a change to a
panel tested, without repeating the annotation step. Its own README lists every
table and what it contains. No unpublished strain appears anywhere in this
repository.

## Use it for your own field

Group 1 never changes — the genes bacteria use on each other are the same in a
rhizosphere, a digester or a fermenter. Group 2 is yours. Copy the example
panel, replace the rows, pass it with `--objective`:

```bash
python cogate.py assess -a data/*.tsv --objective panels/my_panel.tsv
```

**[docs/WRITING_AN_OBJECTIVE_PANEL.md](docs/WRITING_AN_OBJECTIVE_PANEL.md)** explains
every column, the weighting convention, the symbol-collision check, and what must
*not* go in an objective panel — with a worked example for anaerobic digestion in
which Group 1 is untouched and Group 2 is replaced wholesale.

## Documentation

- [docs/CONSORTIUM_DESIGN.md](docs/CONSORTIUM_DESIGN.md) — the two-layer model, gate statuses, scoring, how to read the outputs
- [docs/WRITING_AN_OBJECTIVE_PANEL.md](docs/WRITING_AN_OBJECTIVE_PANEL.md) — writing a Group 2 panel for your own domain
- [docs/IMMUNITY_CROSSCHECK.md](docs/IMMUNITY_CROSSCHECK.md) — the sequence-level tier
- [examples/benchmark_set.md](examples/benchmark_set.md) — ten public genomes to reproduce a run on

## Limitations

The pipeline reads annotations and inherits their errors; a cluster the
annotator missed is invisible to the gate, and absence of a call is not absence
of a gene. Immunity assignments come from the literature — firm for
lanthipeptides and T6SS effector–immunity pairs, weaker for sactipeptides and
efflux-mediated tolerance, and absent for five antagonistic trait classes that are reported
as `unresolved` rather than guessed at. The panel covers documented systems,
which biases it toward well-studied *Bacillus* and *Pseudomonas* biology.

Gene content is not expression: a complete cluster may be silent, and an
immunity gene that is present may be insufficient at the concentration a
partner achieves. **Every status is a hypothesis with an experiment attached.**
The output is a prioritised experimental programme, not a substitute for one.

## Archived release

Each tagged release is archived on Zenodo with a DOI, so a version can be cited
and downloaded independently of GitHub.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25239425.svg)](https://doi.org/10.5281/zenodo.25239425)

The DOI above is the concept DOI: it always resolves to the newest archived
release, and it is the one to cite. Each release also gets a DOI of its own,
listed on the Zenodo record.

## Citation

A manuscript describing the method is in preparation. Until it appears, please
cite the software — `CITATION.cff` in this repository carries the metadata, and
GitHub's "Cite this repository" button will format it for you.

The licence below lets you use CoGate for anything, including commercially,
without asking. Citing it is a scientific courtesy rather than a legal
obligation, but it is what keeps the work going, so please do.

## Licence

MIT — see [LICENSE](LICENSE). Use it, change it, build on it, ship it in a
product if you like. The only condition is that the copyright notice travels
with the code.
