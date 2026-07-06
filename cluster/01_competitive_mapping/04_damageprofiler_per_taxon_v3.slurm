#!/bin/bash
#SBATCH -J damageprofiler_v3
#SBATCH -o /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/damageprofiler_%A_%a.out
#SBATCH -e /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/damageprofiler_%A_%a.err
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=32G

# ============================================================
# damageprofiler_per_taxon_v3.slurm
#
# Root cause of all-zero output: DAMAGE_PLOT_LEN was set to 25,
# but merged reads are 35-100bp. DamageProfiler v1.1 allocates
# internal arrays of size -l; any read longer than -l throws
# ArrayIndexOutOfBoundsException and is skipped entirely.
# Fix: use -l 100 (same as v2), matching the default and covering
# all read lengths in the merged BAMs.
#
# DamageProfiler v1.1 also crashes when writing DNA_composition_sample.txt
# for reads >=100bp. This is cosmetic — damage outputs are written first.
# ============================================================

set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

BASE="/fast/AG_Forslund/shared/Theda/Ancient"
V2="${BASE}/compmap_v2"
V3="${BASE}/compmap_v3"

BAMLIST="${V3}/lists/auth_bam_list.tsv"
REFROOT="${V2}/refs_top3_per_genus"
OUTROOT="${V3}/damageprofiler"

READLEN=100   # must be >= max read length in BAM; default in DamageProfiler is 100

CONDA_EXACT="/fast/home/t/tbartol/miniforge3/bin/conda"
ENV_NAME="ancient_auth"

eval "$(${CONDA_EXACT} shell.bash hook)"
conda activate "$ENV_NAME"

mkdir -p "$OUTROOT"

IDX="${SLURM_ARRAY_TASK_ID:-1}"
LINE_NUM=$((IDX + 1))
LINE=$(sed -n "${LINE_NUM}p" "$BAMLIST" || true)

if [[ -z "$LINE" ]]; then
    echo "[SKIP] No input on line ${LINE_NUM}"
    exit 0
fi

sample=$(echo "$LINE" | cut -f1)
taxid=$(echo  "$LINE" | cut -f2)
bam=$(echo    "$LINE" | cut -f3)
n_reads=$(echo "$LINE" | cut -f4)

ref="${REFROOT}/${taxid}/ref.fa"
out="${OUTROOT}/${sample}_${taxid}"

if [[ ! -s "$bam" ]]; then
    echo "[SKIP] BAM missing: $bam"
    exit 0
fi

if [[ ! -s "$ref" ]]; then
    echo "[SKIP] REF missing for taxid ${taxid}"
    exit 0
fi

if [[ ! -f "${ref}.fai" ]]; then
    samtools faidx "$ref"
fi

# Idempotency — skip if already done with valid output
if [[ -s "${out}/5pCtoT_freq.txt" ]] && \
   [[ -s "${out}/3pGtoA_freq.txt" ]] && \
   [[ $(wc -l < "${out}/5pCtoT_freq.txt") -gt 3 ]] && \
   [[ "${FORCE:-0}" != "1" ]]; then
    echo "[i] Already done for ${sample}_${taxid} — skipping"
    exit 0
fi

mkdir -p "$out"

echo "[i] Running DamageProfiler on v3 BAM"
echo "[i] Sample:  $sample"
echo "[i] TaxID:   $taxid"
echo "[i] BAM:     $bam"
echo "[i] REF:     $ref"
echo "[i] Reads:   $n_reads"
echo "[i] Length:  $READLEN"

# Run DamageProfiler — ignore exit code (v1.1 cosmetic crash on DNA comp output)
set +e
damageprofiler \
  -i "$bam" \
  -r "$ref" \
  -o "$out" \
  -l "$READLEN" \
  -t 15 \
  -title "${sample}_${taxid}" \
  > "${out}/damageprofiler.stdout.log" 2> "${out}/damageprofiler.stderr.log"
DP_EXIT=$?
set -e

# Verify the damage outputs we actually need
if [[ -s "${out}/5pCtoT_freq.txt" ]] && \
   [[ -s "${out}/3pGtoA_freq.txt" ]] && \
   [[ $(wc -l < "${out}/5pCtoT_freq.txt") -gt 3 ]]; then

    if [[ "$DP_EXIT" -ne 0 ]]; then
        if grep -q "ArrayIndexOutOfBounds\|writeDNAComp\|DNA_composition" \
           "${out}/damageprofiler.stderr.log" 2>/dev/null; then
            echo "[DONE] ${sample}_${taxid} — damage OK (cosmetic DNA comp crash swallowed)"
        else
            echo "[DONE] ${sample}_${taxid} — damage OK (non-zero exit but data present)"
        fi
    else
        echo "[DONE] ${sample}_${taxid} — clean run"
    fi
    exit 0
fi

echo "[ERR] DamageProfiler produced no valid damage output (exit=$DP_EXIT)"

if grep -q "NullPointerException" "${out}/damageprofiler.stderr.log" 2>/dev/null && \
   [[ "$n_reads" -lt 50 ]]; then
    echo "[EXPECTED] NPE on $n_reads reads — insufficient data"
    exit 0
fi

echo "[ERR] See: ${out}/damageprofiler.stderr.log"
tail -20 "${out}/damageprofiler.stderr.log"
exit 10
