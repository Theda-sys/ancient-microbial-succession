#!/bin/bash
# build_auth_candidates_v3_filtered.sh
# Builds a filtered auth_remap candidates list:
#   - ALWAYS include the 4 target taxa regardless of read count
#   - OTHERWISE require >= MIN_READS in v3 comp_map taxid_report

set -euo pipefail

BASE=/fast/AG_Forslund/shared/Theda/Ancient
V3=$BASE/compmap_v3

COMPMAP_DIR=$V3/bam_bt2/competitive
OUT=$V3/lists/auth_remap_candidates_v3_filtered.tsv

# Target taxa always included (your 4 confirmed genera)
TARGET_TAXIDS="261284 1916956 171865 3345111"

# Minimum reads in comp_map to include non-target pairs
MIN_READS=${MIN_READS:-10}

mkdir -p "$(dirname "$OUT")"
echo -e "sample\ttaxid\tcomp_reads\ttier" > "$OUT"

for SAMPLE_DIR in "$COMPMAP_DIR"/SRR*/; do
    SAMPLE=$(basename "$SAMPLE_DIR")
    REPORT="$SAMPLE_DIR/${SAMPLE}.taxid_report.tsv"
    
    [[ ! -s "$REPORT" ]] && continue
    
    # Read taxid_report: sample taxid reads evenness_pct mean_read_len pass_evenness note
    awk -F'\t' -v target="$TARGET_TAXIDS" -v min="$MIN_READS" '
      BEGIN {
        n = split(target, arr, " ")
        for (i=1; i<=n; i++) tgt[arr[i]] = 1
      }
      NR > 1 {
        sample = $1
        taxid = $2
        reads = $3
        if (reads == "NA") reads = 0
        
        if (taxid in tgt) {
          print sample "\t" taxid "\t" reads "\ttarget"
        } else if (reads + 0 >= min) {
          print sample "\t" taxid "\t" reads "\tnon_target"
        }
      }' "$REPORT" >> "$OUT"
done

echo ""
echo "=== FILTERED CANDIDATES SUMMARY ==="
TOTAL=$(($(wc -l < "$OUT") - 1))
TARGETS=$(awk -F'\t' 'NR>1 && $4=="target"' "$OUT" | wc -l)
NONTARGETS=$(awk -F'\t' 'NR>1 && $4=="non_target"' "$OUT" | wc -l)

echo "Total pairs:      $TOTAL"
echo "Target pairs:     $TARGETS (all included regardless of read count)"
echo "Non-target pairs: $NONTARGETS (comp_map reads >= $MIN_READS)"
echo ""
echo "=== Pairs per sample ==="
awk -F'\t' 'NR>1 {c[$1]++} END{for(s in c) print c[s]"\t"s}' "$OUT" | sort -n | tail -10
echo ""
echo "=== Target taxon coverage ==="
for t in $TARGET_TAXIDS; do
    n=$(awk -F'\t' -v t="$t" 'NR>1 && $2==t' "$OUT" | wc -l)
    echo "Taxid $t: $n samples"
done
echo ""
echo "Output: $OUT"
