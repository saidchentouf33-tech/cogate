#!/usr/bin/env bash
# End-to-end run on the ten public benchmark genomes.
#   usage: bash examples/run_benchmark.sh [workdir] [bakta_db] [threads]
#
# Steps: fetch genomes -> annotate with Bakta -> score -> gate and rank
#        -> optional sequence-level immunity cross-check.
# Re-running is safe: each step skips work that is already done.
set -euo pipefail

WORK="${1:-benchmark}"
BAKTA_DB="${2:-${BAKTA_DB:-}}"
THREADS="${3:-$( (command -v nproc >/dev/null && nproc) || echo 4 )}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

mkdir -p "$WORK"/{genomes,annot,results}

echo "=============================================================="
echo " 1/4  fetching genomes"
echo "=============================================================="
bash "$HERE/examples/fetch_benchmark_genomes.sh" "$WORK/genomes"

echo
echo "=============================================================="
echo " 2/4  annotating with Bakta   (threads: $THREADS)"
echo "=============================================================="
if ! command -v bakta >/dev/null; then
    echo "bakta is not on PATH. Install it with:"
    echo "    conda install -c conda-forge -c bioconda bakta"
    exit 1
fi
if [ -z "$BAKTA_DB" ] || [ ! -d "$BAKTA_DB" ]; then
    echo "No Bakta database. Pass it as argument 2 or set BAKTA_DB."
    echo "    bakta_db download --output /path/to/db --type full"
    echo "  (light is ~1.3 GB and much faster, but leaves more proteins"
    echo "   unnamed - which is exactly the blind spot this pipeline cares"
    echo "   about. Prefer full unless storage forbids it.)"
    exit 1
fi

for f in "$WORK"/genomes/*.fna; do
    s="$(basename "$f" .fna)"
    if [ -s "$WORK/annot/$s/$s.tsv" ]; then
        echo "  = $s already annotated"; continue
    fi
    echo "  > $s"
    bakta --db "$BAKTA_DB" --output "$WORK/annot/$s" --prefix "$s" \
          --threads "$THREADS" --force "$f" > "$WORK/annot/$s.log" 2>&1 \
        || { echo "    bakta failed for $s - see $WORK/annot/$s.log"; exit 1; }
done

echo
echo "=============================================================="
echo " 3/4  scoring against both panels"
echo "=============================================================="
# name the annotation tables explicitly: a glob would also catch Bakta's
# <sample>.hypotheticals.tsv companion files
TSVS=()
for f in "$WORK"/genomes/*.fna; do
    s="$(basename "$f" .fna)"
    [ -s "$WORK/annot/$s/$s.tsv" ] && TSVS+=("$WORK/annot/$s/$s.tsv")
done
echo "  using ${#TSVS[@]} annotation table(s)"

python3 "$HERE/scripts/gene_assessment.py" \
    -a "${TSVS[@]}" \
    --core "$HERE/panels/panel_core_compatibility.tsv" \
    --objective "$HERE/panels/panel_objective_phosphate_pgpr.tsv" \
    -o "$WORK/results"

echo
echo "=============================================================="
echo " 4/4  gate, then rank"
echo "=============================================================="
for ctx in cereal maize wheat potato; do
    python3 "$HERE/scripts/consortium_design.py" \
        -i "$WORK/results" -o "$WORK/results/$ctx" --context "$ctx"
done

echo
if command -v diamond >/dev/null || command -v blastp >/dev/null; then
    echo "=============================================================="
    echo " extra  sequence-level immunity cross-check"
    echo "=============================================================="
    mkdir -p "$WORK/proteins"
    for f in "$WORK"/annot/*/*.faa; do
        cp -n "$f" "$WORK/proteins/" 2>/dev/null || true
    done
    python3 "$HERE/scripts/immunity_crosscheck.py" \
        -i "$WORK/results" --proteins "$WORK/proteins" \
        --core "$HERE/panels/panel_core_compatibility.tsv"
    python3 "$HERE/scripts/consortium_design.py" \
        -i "$WORK/results" -o "$WORK/results/cereal_seq" --context cereal \
        --protection-override "$WORK/results/13_protection_override.tsv"
    echo "  compare $WORK/results/cereal and $WORK/results/cereal_seq"
else
    echo "(skipping the sequence-level cross-check: no diamond or blastp on PATH)"
fi

echo
echo "done. start with:"
echo "  $WORK/results/cereal/10_consortium_design_report.md"
echo "  $WORK/results/cereal/08_pairwise_compatibility.tsv"
