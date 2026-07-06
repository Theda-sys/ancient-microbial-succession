#!/bin/bash
# build_auth_bam_list_v3.sh
# Generates the auth_bam_list.tsv feeding mosdepth and DamageProfiler

set -euo pipefail

BASE=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v3
AUTH_DIR=$BASE/auth_remap
OUT=$BASE/lists/auth_bam_list.tsv

# Minimum reads to include a BAM (DamageProfiler needs reads for meaningful damage patterns)
MIN_READS=${MIN_READS:-10}

mkdir -p "$(dirname "$OUT")"

# Format: sample<TAB>taxid<TAB>bam_path<TAB>n_reads
echo -e "sample\ttaxid\tbam\tn_reads" > "$OUT"

total=0
kept=0
skipped_low=0

for BAM in $AUTH_DIR/*/*/*.auth.bam; do
    [[ -s "$BAM" ]] || continue
    total=$((total + 1))
    
    # Extract sample and taxid from path
    SAMPLE=$(basename "$(dirname "$(dirname "$BAM")")")
    TAXID=$(basename "$(dirname "$BAM")")
    
    # Get read count
    N_READS=$(samtools view -c "$BAM" 2>/dev/null || echo 0)
    
    if [[ "$N_READS" -ge "$MIN_READS" ]]; then
        echo -e "${SAMPLE}\t${TAXID}\t${BAM}\t${N_READS}" >> "$OUT"
        kept=$((kept + 1))
    else
        skipped_low=$((skipped_low + 1))
    fi
done

echo ""
echo "=== AUTH BAM LIST SUMMARY ==="
echo "Total BAMs found:        $total"
echo "Kept (reads >= $MIN_READS):     $kept"
echo "Skipped (reads < $MIN_READS):  $skipped_low"
echo ""
echo "Output: $OUT"
echo ""
echo "=== Sample lines ==="
head -5 "$OUT"
