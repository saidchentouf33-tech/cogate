# Sequence-level immunity cross-check

`scripts/immunity_crosscheck.py`

## Why this step exists

The gate decides whether a target is protected against a producer's antagonistic trait by
looking for immunity genes in the target's **annotation**. That is the weakest
link in the pipeline, for a specific reason: immunity determinants are small
(often under 100 aa) and fast-evolving, which is precisely the profile of a
protein an annotator leaves as `hypothetical protein`.

An immunity gene that exists but was never named is invisible to the gate, and
the pair is blocked for no biological reason.

This matters more in a gate than in a trait table, because the two kinds of
annotation error are not symmetric — they push the same way:

- a **false antagonistic trait** call removes a strain from every combination it appears in
- a **missed immunity** call also removes a strain, by blocking a pair that
  would in fact be fine

Nothing cancels. Annotation error systematically over-blocks.

## What it does differently

It uses the **producer's own immunity protein as the query** against the
target's proteome, rather than searching both against a generic reference set.

### 1. The producer is a built-in positive control

A strain that makes a toxin has to survive it, so its own immunity protein must
be somewhere in its proteome. Two very different situations follow:

| can the query be found in the producer? | what the target tells you |
|---|---|
| yes | the method works for this determinant — absence in the target is **real information** |
| no | the method is **blind** to this determinant — absence in the target means nothing |

The annotation pass cannot distinguish these and reports both as "no immunity".
This script reports the second as `undetermined`.

### 2. Immunity is variant-specific

A cognate immunity protein is matched to the particular toxin variant its own
cluster produces. A target carrying a protein 90% identical to *this producer's*
immunity protein is good evidence that it survives *this producer's* molecule.
A distant homologue of some reference immunity protein is much weaker evidence,
and that is what a generic database search would give you.

## Calls

| call | meaning |
|---|---|
| `protected` | a hit in the target above both thresholds |
| `not_protected` | the producer's own immunity was found, but the target has no comparable protein |
| `undetermined` | the producer's own immunity was not found either, or no immunity determinant is described for this class at all |

Defaults are 35% identity and 60% query coverage. They are deliberately
permissive, because immunity proteins diverge fast and a strict cut-off
reintroduces exactly the false negatives this step removes. Raise them with
`--min-identity` / `--min-coverage` if you would rather under-call protection.

## Feeding it back

`13_protection_override.tsv` lists strain/class protections confirmed at
sequence level. Pass it to the gate:

```bash
python scripts/consortium_design.py -i results -o results/ctx_seq \
    --context cereal --protection-override results/13_protection_override.tsv
```

These are **added** to what the annotation found and never subtracted from it.
The cross-check can only ever unblock a pair, never block one — a protein the
annotator missed is still a real protein, but a weak sequence hit is not grounds
for overruling a positive annotation call.

## Requirements

A protein aligner on PATH:

```bash
conda install -c bioconda diamond     # preferred, fast
conda install -c bioconda blast       # or
apt-get install ncbi-blast+
```

Plus Bakta's `.faa` protein files, whose headers must start with the locus tag
(Bakta's default). Pass a directory of `<strain>.faa`, or explicit pairs:

```bash
python scripts/immunity_crosscheck.py -i results --proteins proteins/
python scripts/immunity_crosscheck.py -i results --proteins s1=a.faa s2=b.faa
```

This is the only step in the pipeline that needs anything beyond the Python
standard library, and it is optional.

## What it does not fix

Some immunity is not a protein at all — efflux-mediated tolerance, or a target
site modified so the toxin no longer binds. Those will never be found by a
protein search, and the class will stay `undetermined`.

A producer can also genuinely lack a dedicated immunity gene, surviving by
compartmentalising the toxin or exporting it before it folds. So
"not found in the producer" is strong evidence of a detection failure, but it
is not proof of one.

And sequence similarity is still not function. A protein 55% identical to a
known immunity determinant may be inactive. This step raises the accuracy of
the gate; it does not reach the phenotype. Gene content describes genomes,
not what the organisms do when they meet.
