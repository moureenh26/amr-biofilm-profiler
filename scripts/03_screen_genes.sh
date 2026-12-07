#!/usr/bin/env bash
# Screen QC-passed genomes with AMRFinderPlus and Abricate (VFDB).
# Usage: bash scripts/03_screen_genes.sh [max_genomes]   (default: all)
set -u
GEN=data/raw/genomes/ncbi_dataset/data
OUT=results/screen
META=results/qc_passed_metadata.tsv
MAX=${1:-100000}
mkdir -p "$OUT/amrfinder" "$OUT/abricate"
tail -n +2 "$META" | cut -f1,10 | head -n "$MAX" | while IFS=$'\t' read -r acc species; do
  fna=$(ls "$GEN/$acc/"*_genomic.fna 2>/dev/null | head -1)
  if [ -z "$fna" ]; then echo "missing fasta: $acc" >&2; continue; fi
  case "$species" in
    Ecoli)   org=Escherichia ;;
    Saureus) org=Staphylococcus_aureus ;;
    *) echo "unknown species for $acc" >&2; continue ;;
  esac
  [ -s "$OUT/amrfinder/$acc.tsv" ] || \
    amrfinder -n "$fna" --organism "$org" --plus --threads 4 -o "$OUT/amrfinder/$acc.tsv"
  [ -s "$OUT/abricate/$acc.vfdb.tsv" ] || \
    abricate --db vfdb --minid 80 --mincov 80 "$fna" > "$OUT/abricate/$acc.vfdb.tsv"
  echo "done $acc"
done
