#!/bin/bash
# Concatenate per-sample samtools coverage outputs into a single long TSV
# with a sample column prepended.

cd /fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127/MAG_backmap/coverage

OUT="all_coverage_long.tsv"

# Header (sample column + the 9 samtools-coverage columns, # stripped)
printf "sample\tcontig\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n" > "$OUT"

# Append each sample's body rows, prepending sample ID
for f in *.MAG23_coverage.tsv; do
  sample="${f%.MAG23_coverage.tsv}"
  awk -v s="$sample" 'NR>1 {print s "\t" $0}' "$f" >> "$OUT"
done

# Sanity checks
echo "Total rows (including header):"
wc -l "$OUT"
echo
echo "Unique samples:"
awk -F'\t' 'NR>1 {print $1}' "$OUT" | sort -u | wc -l
echo
echo "Unique MAGs (stripping __k141 suffix):"
awk -F'\t' 'NR>1 {sub(/__k141.*$/, "", $2); print $2}' "$OUT" | sort -u | wc -l
echo
echo "File size:"
ls -lh "$OUT"
echo
echo "Compressing..."
gzip -kf "$OUT"
ls -lh "$OUT".gz
