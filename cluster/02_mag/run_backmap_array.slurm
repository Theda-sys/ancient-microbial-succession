#!/usr/bin/env bash
#SBATCH --job-name=MAG23_backmap
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127/MAG_backmap/logs/backmap_%A_%a.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127/MAG_backmap/logs/backmap_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --array=1-42%10        # 42 samples, max 10 concurrent — tune to your queue

set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

# ── Environment ───────────────────────────────────────────────────────────────
source /fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh
conda activate mag_align

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE="/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127"
NEW_DIR="${BASE}/MAG_backmap"
REF_IDX="${NEW_DIR}/reference/MAG_23_confirmed.mmi"
BAM_DIR="${NEW_DIR}/bam"
STAT_DIR="${NEW_DIR}/stats"
SAMPLE_CSV="${NEW_DIR}/mag_samples_processed.csv"

mkdir -p "${BAM_DIR}" "${STAT_DIR}"

# ── Pick the sample for this array task ───────────────────────────────────────
# Expect header in CSV; array index 1 = first data row
LINE_NO=$(( SLURM_ARRAY_TASK_ID + 1 ))
ROW=$(sed -n "${LINE_NO}p" "${SAMPLE_CSV}")

IFS=',' read -r sample group r1 r2 platform <<<"${ROW}"
sample="${sample//\"/}"
r1="${r1//\"/}"
r2="${r2//\"/}"

echo "=== Task ${SLURM_ARRAY_TASK_ID}: ${sample} ==="
echo "R1: ${r1}"
echo "R2: ${r2}"

# ── Sanity checks ─────────────────────────────────────────────────────────────
[[ -f "${REF_IDX}" ]] || { echo "ERROR: index not found"; exit 1; }
[[ -f "${r1}"    ]] || { echo "ERROR: R1 missing for ${sample}"; exit 1; }
[[ -f "${r2}"    ]] || { echo "ERROR: R2 missing for ${sample}"; exit 1; }

BAM="${BAM_DIR}/${sample}.MAG23.bam"
FLAGSTAT="${STAT_DIR}/${sample}.flagstat.txt"
COVERAGE="${STAT_DIR}/${sample}.coverage.tsv"

# ── Resume logic: skip if already done ────────────────────────────────────────
if [[ -f "${BAM}" && -f "${BAM}.bai" && -f "${FLAGSTAT}" && -f "${COVERAGE}" ]]; then
    echo "Already complete — skipping"
    exit 0
fi

# ── SINGLE-PASS mapping ───────────────────────────────────────────────────────
# tee the raw SAM stream to:
#   (a) flagstat  → total/mapped/unmapped for the whole sample
#   (b) filter to primary + mapped → sort → final BAM
#
# -F 0x904 = drop unmapped (0x4) + secondary (0x100) + supplementary (0x800)
echo "Mapping (single pass with stream split)..."

minimap2 \
    -t "${SLURM_CPUS_PER_TASK}" \
    -ax sr \
    --secondary=no \
    "${REF_IDX}" \
    "${r1}" "${r2}" \
| tee >(samtools flagstat - > "${FLAGSTAT}") \
| samtools view -b -F 0x904 - \
| samtools sort -@ 4 -o "${BAM}" -

samtools index "${BAM}"

# ── Per-contig coverage (primary BAM, no extra filters here) ──────────────────
# samtools coverage columns: rname, startpos, endpos, numreads, covbases,
#   coverage (%), meandepth, meanbaseq, meanmapq
samtools coverage "${BAM}" > "${COVERAGE}"

# ── Parse flagstat summary ────────────────────────────────────────────────────
SUMMARY="${STAT_DIR}/${sample}.summary.tsv"
total=$(awk '/in total/{print $1; exit}'          "${FLAGSTAT}")
mapped=$(awk '/[0-9]+ \+ 0 mapped \(/{print $1; exit}' "${FLAGSTAT}")
unmapped=$(( total - mapped ))
pct_mapped=$(awk -v m="${mapped}" -v t="${total}" 'BEGIN{printf "%.4f", m*100/t}')

{
    echo -e "sample\ttotal_reads\tmapped_reads\tunmapped_reads\tpct_mapped"
    echo -e "${sample}\t${total}\t${mapped}\t${unmapped}\t${pct_mapped}"
} > "${SUMMARY}"

echo "Done: ${sample}"
echo "  total=${total}  mapped=${mapped} (${pct_mapped}%)"
