#!/usr/bin/env bash
#SBATCH --job-name=gtdb_all49
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=200G
#SBATCH --time=2-00:00:00
#SBATCH --gres=localtmp:80G
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127/gdtb_all49/logs/%x.%j.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127/gdtb_all49/logs/%x.%j.err

set -euo pipefail
export LC_ALL=C

WORKDIR="/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127/gdtb_all49"
GENOME_DIR="${WORKDIR}/genomes"
OUTDIR="${WORKDIR}/classify_full"
LOGDIR="${WORKDIR}/logs"
GTDB_DATA="/fast/AG_Forslund/shared/GTDB-Tk/release220"

mkdir -p "${OUTDIR}"
mkdir -p "${LOGDIR}"

export TMPDIR="${SLURM_TMPDIR:-/tmp}"
export PPLACER_SCRATCH="${TMPDIR}/pplacer_scratch"
mkdir -p "${PPLACER_SCRATCH}"
chmod 700 "${TMPDIR}" "${PPLACER_SCRATCH}" || true

source /fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh
conda activate gtdbtk-2.6.1

export GTDBTK_DATA_PATH="${GTDB_DATA}"

echo "========================================"
echo "GTDB-Tk all 49 MAGs"
echo "Start: $(date)"
echo "Node: $(hostname)"
echo "TMPDIR: ${TMPDIR}"
echo "PPLACER_SCRATCH: ${PPLACER_SCRATCH}"
echo "GTDBTK_DATA_PATH: ${GTDBTK_DATA_PATH}"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "========================================"

n_genomes=$(ls "${GENOME_DIR}"/*.fa 2>/dev/null | wc -l)
echo "Input genomes: $n_genomes"

if [ "$n_genomes" -lt 45 ]; then
  echo "ERROR: Expected ~49 genomes, found only $n_genomes"
  echo "Check the collection step."
  exit 1
fi

cd "${GENOME_DIR}"

gtdbtk classify_wf \
    --genome_dir "${GENOME_DIR}" \
    --extension fa \
    --out_dir "${OUTDIR}" \
    --cpus ${SLURM_CPUS_PER_TASK} \
    --pplacer_cpus 2 \
    --tmpdir "${TMPDIR}" \
    --scratch_dir "${PPLACER_SCRATCH}" \
    --skip_ani_screen

echo "========================================"
echo "GTDB-Tk finished: $(date)"
echo "========================================"

# Count results
n_bac=$(tail -n +2 "${OUTDIR}/gtdbtk.bac120.summary.tsv" 2>/dev/null | wc -l || echo 0)
n_arc=$(tail -n +2 "${OUTDIR}/gtdbtk.ar53.summary.tsv" 2>/dev/null | wc -l || echo 0)
n_total=$((n_bac + n_arc))

echo ""
echo "Results:"
echo "  Bacteria: $n_bac"
echo "  Archaea:  $n_arc"
echo "  Total:    $n_total / $n_genomes"

if [ $n_total -lt $((n_genomes - 5)) ]; then
  echo ""
  echo "WARNING: $((n_genomes - n_total)) genomes failed GTDB-Tk internal filters"
  echo "Check ${OUTDIR}/gtdbtk.log for details"
fi
