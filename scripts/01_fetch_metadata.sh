#!/usr/bin/env bash
# Fetch NCBI assembly metadata (GenBank only) per species x country.
set -u
OUT=data/raw
mkdir -p "$OUT"
FIELDS=accession,assminfo-biosample-accession,assminfo-biosample-geo-loc-name,assminfo-biosample-host,assminfo-biosample-isolation-source,assminfo-biosample-collection-date,assmstats-total-sequence-len,assmstats-contig-n50,assmstats-number-of-contigs
declare -A TAX=( [Ecoli]=562 [Saureus]=1280 )
for sp in Ecoli Saureus; do
  for c in Bangladesh India Pakistan Nepal "Sri Lanka"; do
    f="$OUT/${sp}_${c// /_}_meta.tsv"
    datasets summary genome taxon "${TAX[$sp]}" --search "$c" --assembly-source GenBank \
      --assembly-level complete,chromosome,scaffold,contig --as-json-lines \
      | dataformat tsv genome --fields "$FIELDS" > "$f"
    total=$(tail -n +2 "$f" | wc -l)
    match=$(awk -F'\t' -v c="$c" 'NR>1 && index($3,c)==1' "$f" | wc -l)
    human=$(awk -F'\t' -v c="$c" 'NR>1 && index($3,c)==1 && $4=="Homo sapiens"' "$f" | wc -l)
    printf "%s\t%s\ttotal=%s\tcountry_match=%s\thuman=%s\n" "$sp" "$c" "$total" "$match" "$human"
  done
done
