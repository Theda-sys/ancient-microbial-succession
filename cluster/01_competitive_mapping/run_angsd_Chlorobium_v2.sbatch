#!/bin/bash
#SBATCH --job-name=angsd_chloro_v2
#SBATCH --partition=normal
#SBATCH --array=1-12
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/angsd_chloro_v2_%A_%a.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/angsd_chloro_v2_%A_%a.err

set -euo pipefail
export LC_ALL=C

BASE=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v3
TAXID=1094
REF="${BASE}/references/${TAXID}/ref.fa"
OUTDIR="${BASE}/angsd_consensus_v2"       # changed from v1
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUTDIR"

# Sample list: chlorobium_v2_samples.txt (12 dual-auth samples)
mapfile -t SAMPLES < "${BASE}/lists/chlorobium_v2_samples.txt"

IDX="${SLURM_ARRAY_TASK_ID:-1}"
SAMPLE="${SAMPLES[$((IDX-1))]}"
[[ -z "$SAMPLE" ]] && { echo "[ERR] No sample at idx $IDX"; exit 0; }

BAM="${BASE}/auth_remap/${SAMPLE}/${TAXID}/${SAMPLE}.${TAXID}.auth.bam"

echo "[i] SAMPLE=${SAMPLE} TAXID=${TAXID} THREADS=${THREADS} START: $(date)"

[[ -s "$BAM"  ]] || { echo "[ERR] BAM missing: $BAM";  exit 1; }
[[ -f "$REF"  ]] || { echo "[ERR] REF missing: $REF";  exit 1; }
[[ -f "${REF}.fai" ]] || samtools faidx "$REF"

source /fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh
conda activate ANGSD-env

echo "[i] Reads in BAM: $(samtools view -c $BAM)"

# Trim 10 bp from both termini
TRIM_BAM="${OUTDIR}/${SAMPLE}.${TAXID}.trim.bam"
bam trimBam "$BAM" "$TRIM_BAM" 10
samtools index "$TRIM_BAM"

# ANGSD pseudo-haploid consensus
angsd \
  -i           "$TRIM_BAM" \
  -ref         "$REF" \
  -doFasta     2 \
  -doCounts    1 \
  -setMinDepth 2 \
  -minMapQ     30 \
  -minQ        30 \
  -P           "$THREADS" \
  -out         "${OUTDIR}/${SAMPLE}.${TAXID}"

# Callable sites
if [[ -f "${OUTDIR}/${SAMPLE}.${TAXID}.fa.gz" ]]; then
  N_CALL=$(zcat "${OUTDIR}/${SAMPLE}.${TAXID}.fa.gz" \
    | grep -v "^>" | tr -cd 'ACGTacgt' | wc -c)
  N_TOT=$(zcat "${OUTDIR}/${SAMPLE}.${TAXID}.fa.gz" \
    | grep -v "^>" | tr -d '\n' | wc -c)
  echo "[DONE] ${SAMPLE}: ${N_CALL} callable / ${N_TOT} total bp"
  # Append to summary (flock prevents race condition)
  (
    flock -x 200
    echo -e "${SAMPLE}\t${N_CALL}\t${N_TOT}" \
      >> "${OUTDIR}/callable_sites_v2.txt"
  ) 200>"${OUTDIR}/callable_sites_v2.lock"
else
  echo "[WARN] No consensus output for ${SAMPLE}"
fi

rm -f "$TRIM_BAM" "${TRIM_BAM}.bai"

echo "[FINISH] $(date)"
