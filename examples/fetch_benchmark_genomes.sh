#!/usr/bin/env bash
# Download the ten public benchmark genomes described in benchmark_set.md.
#   usage: bash examples/fetch_benchmark_genomes.sh [outdir]
# Needs curl and gunzip. ~55 MB compressed.
set -euo pipefail
OUT="${1:-data}"
mkdir -p "$OUT"

BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF"

fetch () {                       # fetch <label> <accession> <assembly_name>
    local label="$1" acc="$2" name="$3"
    local p="${acc#GCF_}"; p="${p%%.*}"
    local url="$BASE/${p:0:3}/${p:3:3}/${p:6:3}/${acc}_${name}/${acc}_${name}_genomic.fna.gz"
    if [ -s "$OUT/$label.fna" ]; then
        echo "  = $label already present"; return
    fi
    echo "  > $label  ($acc)"
    curl -sS --fail --max-time 300 "$url" -o "$OUT/$label.fna.gz"
    gunzip -f "$OUT/$label.fna.gz"
}

echo "downloading ten benchmark genomes into $OUT/"
fetch Bvelezensis_FZB42      GCF_000015785.2 ASM1578v2
fetch Bamyloliquefaciens_DSM7 GCF_000196735.1 ASM19673v1
fetch Bsubtilis_168          GCF_000009045.1 ASM904v1
fetch Pprotegens_Pf5         GCF_000012265.1 ASM1226v1
fetch Pprotegens_CHA0        GCF_900560965.1 PPRCHA0
fetch Pfluorescens_SBW25     GCF_931907645.1 MPBAS00001
fetch Pputida_KT2440         GCF_045571375.1 LBNL_KT2440_1968
fetch Bcereus_ATCC14579      GCF_006094295.1 ASM609429v1
fetch Ppolymyxa_E681         GCF_014706575.1 ASM1470657v1
fetch Avinelandii_DJ         GCF_036687375.1 ASM3668737v1

echo
echo "done. $(ls -1 "$OUT"/*.fna 2>/dev/null | wc -l) genomes in $OUT/"
echo "next: annotate each with Bakta (see examples/benchmark_set.md), then run"
echo "      python cogate.py assess -a <annot>/<name>/<name>.tsv ... -o results"
