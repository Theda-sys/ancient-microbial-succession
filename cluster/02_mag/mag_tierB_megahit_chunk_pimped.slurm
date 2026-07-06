#!/usr/bin/env bash
#SBATCH --job-name=mag_tierB_chunk_pimped
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=7-00:00:00
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/logs/%x.%j.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/logs/%x.%j.err

set -euo pipefail
export LC_ALL=C

# --- INPUTS ---
CH="${1:?need chunk id like 00}"

PROJECT_ABS="/fast/AG_Forslund/shared/Theda/Ancient"
META_ABS="${PROJECT_ABS}/meta_assam"
CHUNK_DIR="${META_ABS}/sheets/chunks_tierB_4x10"

READS_CSV="${CHUNK_DIR}/mag_samples_part_${CH}.csv"
ASM_CSV="${CHUNK_DIR}/assemblies_part_${CH}.csv"

# --- OUTPUTS ---
RUNROOT="${PROJECT_ABS}/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127"
OUTDIR="${RUNROOT}/chunk_${CH}"
WORKDIR="${RUNROOT}/work_chunk_${CH}"

# --- DATABASES ---
GTDB_DB="/fast/AG_Forslund/shared/GTDB-Tk/release220"
CHECKM2_DB="/fast/home/t/tbartol/databases/CheckM2_database/uniref100.KO.1.dmnd"
PROKKA_DB="/fast/AG_Forslund/shared/Theda/Ancient/prokka_db_complete"

# --- NEXTFLOW ENV ---
export NXF_HOME="${PROJECT_ABS}/.nextflow/_global"
export NXF_WORK="${WORKDIR}"
export NXF_SCRATCH="/fast/AG_Forslund/temp/tbartol_mag/nxf_scratch"
export TMPDIR="/fast/AG_Forslund/temp/tbartol_mag/tmp"
export MPLCONFIGDIR="${TMPDIR}/mplconfig"
export _JAVA_OPTIONS="-Djava.io.tmpdir=${TMPDIR}"

# --- APPTAINER BINDING ---
export APPTAINER_BINDPATH="${PROKKA_DB}:/opt/conda/db,${TMPDIR},${PROJECT_ABS},/fast"

mkdir -p "$NXF_HOME" "$NXF_SCRATCH" "$TMPDIR" "$MPLCONFIGDIR" "$OUTDIR" "$WORKDIR" "${META_ABS}/logs"

# --- EXECUTION ---
source /fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh
conda activate nf-driver
source "${META_ABS}/env/setup_nfcore_mag.sh"

echo "[INFO] Starting Chunk ${CH}"

RESUME_FLAG="-resume"

nextflow run nf-core/mag -r 5.3.0 \
  --input "${READS_CSV}" \
  --assembly_input "${ASM_CSV}" \
  --outdir "${OUTDIR}" \
  --binning_map_mode group \
  --ancient_dna \
  --pydamage_accuracy 0.5 \
  --gtdb_db "${GTDB_DB}" \
  --checkm2_db "${CHECKM2_DB}" \
  --skip_concoct \
  --skip_metabinner \
  --skip_comebin \
  --skip_prokka \
  --refine_bins_dastool \
  -profile apptainer \
  -c "${META_ABS}/configs/nextflow_slurm_singularity_nf25safe.config" \
  -c "${META_ABS}/configs/mag_resources.config" \
  -with-report "${OUTDIR}/pipeline_report_${SLURM_JOB_ID}.html" \
  -with-timeline "${OUTDIR}/pipeline_timeline_${SLURM_JOB_ID}.html" \
  -work-dir "${WORKDIR}" \
  ${RESUME_FLAG}
