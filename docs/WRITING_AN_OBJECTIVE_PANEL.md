# Writing your own objective panel

This is the part of the method you are meant to change.

The pipeline has two panels and they answer two different questions:

| | file | who writes it | question it answers |
|---|---|---|---|
| **Group 1** | `panels/panel_core_compatibility.tsv` | shipped, mandatory | Can these strains live together, and is each one safe to use as a product? |
| **Group 2** | `resources/panel_objective_*.tsv` | **you** | What is this consortium being selected *for*? |

Group 1 is domain-independent. Bacteriocins, immunity determinants, type VI
secretion and quorum quenching behave the same way whether your consortium is
meant for a wheat field, a bioreactor, a fermented food or a contaminated soil,
so it applies unchanged to every study and is not a place to encode your
objective.

Group 2 is where your field goes. The example shipped here is phosphate
solubilisation and plant–microbe interaction, because that is the problem the
accompanying study addresses. Replace it with your own and nothing else in the
pipeline changes.

---

## 1. Copy the example and edit it

```bash
cp panels/panel_objective_phosphate_pgpr.tsv resources/panel_objective_myfield.tsv
```

Run with it:

```bash
python scripts/gene_assessment.py -a data/*.tsv \
    --core panels/panel_core_compatibility.tsv \
    --objective resources/panel_objective_myfield.tsv \
    -o results
```

or in `config/config.yaml`:

```yaml
consortium:
  objective_panels:
    - resources/panel_objective_myfield.tsv
```

More than one objective panel can be given; they are concatenated, so a shared
base panel plus a project-specific supplement is a reasonable pattern.

---

## 2. The columns

| column | what to put in it |
|---|---|
| `layer` | `O` for every row in an objective panel |
| `group_id` | `O1`…`O9`. Groups are the unit of coverage scoring and of context weighting |
| `group` | readable group name, repeated on every row of that group |
| `submodule` | pathway or system within the group; free text |
| `gene` | canonical gene symbol, matched case-insensitively against the annotation |
| `aliases` | other symbols for the same gene, comma-separated. For a `biosynthesis` row, list the whole pathway's genes here — completeness is computed across them |
| `ec` | EC number, matched against the annotation's EC and DbXrefs fields |
| `ko` | KEGG orthology id (`K01234`); Bakta's `KEGG:K01234` form is recognised |
| `product_regex` | case-insensitive regex on the product description. Use only where symbols are unreliable, and keep it tight |
| `role` | `function`, `cofactor`, `transport`, `regulator`, `sensor`, `biosynthesis`, or `negative` |
| `weight` | `1` supporting, `2` informative, `3` diagnostic for the trait |
| `system_class` | unused in this layer; write `-` |
| `counters` | unused in this layer; write `-` |
| `notes` | why the gene is there, and anything a reader should distrust about it |

The file is tab-separated with 14 columns on every row, `#` comment lines are
ignored, and empty cells should be written `-`.

---

## 3. Rules that make a panel work

**Group by what limits the outcome, not by pathway tidiness.** Coverage is
computed per group, and the context weighting applies per group, so a group is
only useful if it is something you would want to weight up or down as a unit.

**Weight 3 means diagnostic.** Reserve it for genes whose absence means the
trait is absent. If every gene in a group is weight 3, the weights are doing no
work.

**Use `role: negative` for traits that count against a strain.** They are
excluded from coverage and reported separately, so a strain is not rewarded for
carrying them. Nitrogen loss and hormone degradation are examples in the
shipped panel.

**Use `role: biosynthesis` for pathways, with the whole pathway in `aliases`.**
Completeness is the fraction of those symbols found: ≥80% complete, 40–79%
partial, <40% auxotrophy candidate. Auxotrophy candidates are what the
cross-feeding term is computed from, so vitamin and amino acid pathways belong
here even when they are not your objective.

**Be careful with `product_regex`.** A match on product wording is reported as
uncertain rather than as presence, which is the right default, but a loose
regex still pollutes the output. `glucose dehydrogenase` will match the
NAD(P)-dependent cytoplasmic enzyme as well as the PQQ-dependent periplasmic
one; those are different reactions.

**Check for symbol collisions after editing.** A symbol that appears in two
rows makes both of them fire on the same feature:

```bash
awk -F'\t' '!/^#/ && NR>1 {print $5}' resources/panel_objective_myfield.tsv | sort | uniq -d
```

---

## 4. Set the context weightings

Weights live at the top of `scripts/consortium_design.py`, in
`CONTEXT_WEIGHTS`, keyed by group id. Edit them to match your groups:

```python
CONTEXT_WEIGHTS = {
    "my_context": {"O1": 3.0, "O2": 1.0, "O3": 2.5, ...},
}
```

A weight of 0 removes a group from the ranking without deleting it from the
panel, which is the clean way to keep a group you are still assembling.

Report the weights you used. They are expert judgement, they change the
ranking, and a reader cannot evaluate the result without them. A sensitivity
analysis — perturb the weights, re-rank, see which designs survive — is worth
running before acting on any ranking.

---

## 5. What not to put in an objective panel

**Antagonistic traits and immunity.** They belong in Group 1, where the directional
compatibility gate can use them. A bacteriocin in an objective panel is scored
as a benefit and never checked against its partners' immunity, which is exactly
the failure the two-layer split exists to prevent.

**Safety determinants.** Toxins, secretion systems and phytotoxins are gates in
Group 1 (`C7`), not traits to be traded off against coverage.

**Housekeeping genes**, unless their absence tells you something. They are
present in every genome and only dilute the coverage denominator.

---

## 6. Worked example of a different field

Anaerobic digestion, say, where the objective is methane yield from a mixed
feedstock. Group 2 might become:

| group | what it covers |
|---|---|
| O1 | hydrolysis: cellulases, hemicellulases, pectinases, proteases |
| O2 | acidogenesis: sugar and amino acid fermentation to volatile fatty acids |
| O3 | acetogenesis: syntrophic fatty acid oxidation |
| O4 | methanogenesis: hydrogenotrophic and acetoclastic markers |
| O5 | interspecies electron transfer: pili, cytochromes |
| O6 | stress: ammonia, pH and temperature tolerance |
| O7 | cross-feeding: vitamin and amino acid pathways |

Group 1 is unchanged. The gate still asks whether the members inhibit one
another, because that question does not depend on what they are being asked to
produce.
