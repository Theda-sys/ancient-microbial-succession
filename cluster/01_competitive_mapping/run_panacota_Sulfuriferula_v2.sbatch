#!/bin/bash
#SBATCH --job-name=panacota_sulfur
#SBATCH --partition=normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v2/logs/panacota_sulfur_%j.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v2/logs/panacota_sulfur_%j.err

set -euo pipefail
export LC_ALL=C

source /fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh
conda activate ANGSD-env

CONTAINER=/fast/AG_Forslund/shared/Theda/Ancient/.containers/panacota.sif
BIND="--bind /fast/AG_Forslund/shared/Theda/Ancient:/fast/AG_Forslund/shared/Theda/Ancient"
RUN="apptainer exec ${BIND} ${CONTAINER}"

GENUS="Sulfuriferula"
SHORT="SULF"  # 4-letter PanACoTA code

GENOME_DIR="/fast/AG_Forslund/shared/Theda/Ancient/compmap_v2/panacota_moderns/${GENUS}"
BASE="/fast/AG_Forslund/shared/Theda/Ancient/panacota_results/${GENUS}"
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${BASE}/annot" "${BASE}/pangenome" "${BASE}/corepers" "${BASE}/align" "${BASE}/phylogeny"

echo "========================================================"
echo " PanACoTA for ${GENUS}"
echo " Genome dir: ${GENOME_DIR}"
echo " Output dir: ${BASE}"
echo " Started:    $(date)"
echo "========================================================"

# 1) Assembly list (23 genomes: 20 Sulfuriferula + 3 Thiobacillus outgroup)
LST="${BASE}/assembly_list.txt"
ls "${GENOME_DIR}"/*.fna \
  | grep -v "prokka-split\|split5N" \
  | grep -v "GCA_031291235.1_genomic.fna" \
  > "${LST}"
echo "[i] Assembly list: $(wc -l < "${LST}") genomes"
cat "${LST}"

# 2) Annotate
echo ""
echo "--- STEP 1: annotate ---"
${RUN} PanACoTA annotate \
    -l "${LST}" \
    -d "${GENOME_DIR}" \
    -r "${BASE}/annot" \
    -n "${SHORT}" \
    --threads "${THREADS}" \
    --force
echo "[DONE] annotate"

LSTINFO=$(ls "${BASE}"/annot/LSTINFO-*.lst 2>/dev/null | head -1)
if [ -z "${LSTINFO}" ]; then
    echo "[ERR] LSTINFO not found" >&2
    ls "${BASE}/annot" >&2
    exit 1
fi
echo "[i] LSTINFO: $(basename "${LSTINFO}")"

# 3) Pangenome
echo ""
echo "--- STEP 2: pangenome ---"
cat "${BASE}"/annot/Proteins/*.prt > "${BASE}/annot/Proteins/${SHORT}.All.prt" 2>/dev/null || true
${RUN} PanACoTA pangenome \
    -l "${LSTINFO}" \
    -n "${SHORT}" \
    -d "${BASE}/annot/Proteins" \
    -o "${BASE}/pangenome" \
    -i 0.7 \
    --threads "${THREADS}"
echo "[DONE] pangenome"

PAN_FILE=$(ls "${BASE}"/pangenome/PanGenome-"${SHORT}".All.prt-clust-0.7-mode1*.lst 2>/dev/null | head -1)
if [ -z "${PAN_FILE}" ]; then
    echo "[ERR] Pangenome file not found" >&2
    ls "${BASE}/pangenome" >&2
    exit 1
fi
echo "[i] Pangenome file: $(basename "${PAN_FILE}")"

# 4) Corepers
echo ""
echo "--- STEP 3: corepers ---"
${RUN} PanACoTA corepers \
    -p "${PAN_FILE}" \
    -l "${LSTINFO}" \
    -o "${BASE}/corepers" \
    -t 0.9 \
    -X
echo "[DONE] corepers"

CORE_FILE=$(ls "${BASE}"/corepers/PersGenome_*.lst 2>/dev/null | head -1)
if [ -z "${CORE_FILE}" ]; then
    echo "[ERR] Corepers file not found" >&2
    ls "${BASE}/corepers" >&2
    exit 1
fi
N_CORE=$(wc -l < "${CORE_FILE}")
echo "[i] Core families: ${N_CORE}"

if [ "${N_CORE}" -lt 2 ]; then
    echo "[WARN] Only ${N_CORE} core families — stopping before align/phylogeny" >&2
    exit 0
fi

# 5) Align
echo ""
echo "--- STEP 4: align ---"
${RUN} PanACoTA align \
    -c "${CORE_FILE}" \
    -l "${LSTINFO}" \
    -n "${SHORT}" \
    -d "${BASE}/annot" \
    -o "${BASE}/align" \
    --threads "${THREADS}"
echo "[DONE] align"

ALN="${BASE}/align/Phylo-${SHORT}/${SHORT}.nucl.grp.aln"
if [ ! -f "${ALN}" ]; then
    echo "[ERR] Alignment not found: ${ALN}" >&2
    ls "${BASE}/align" >&2
    ls "${BASE}/align/Phylo-${SHORT}" >&2 || true
    exit 1
fi
echo "[i] Alignment: ${ALN}"
grep "^>" "${ALN}"

# 6) IQ-TREE (midpoint-rooted; no explicit outgroup)
echo ""
echo "--- STEP 5: IQ-TREE ---"
N_SEQS=$(grep -c "^>" "${ALN}")
BOOT_FLAG="-B 1000 -alrt 1000"
[ "${N_SEQS}" -le 3 ] && BOOT_FLAG=""

iqtree -s "${ALN}" -m GTR+F+I+R4 --threads "${THREADS}" \
    ${BOOT_FLAG} \
    --prefix "${BASE}/phylogeny/${GENUS}_core_genome" \
    -redo

echo "[DONE] IQ-TREE — $(date)"
echo "All done."
