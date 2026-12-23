#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=19_bigwig_auc
#SBATCH -c 4
#SBATCH -t 0-04:00:00
#SBATCH --array=1-50
#SBATCH -o logs/19_bigwig_auc.%a.txt
#SBATCH -e logs/19_bigwig_auc.%a.txt

## gencode_latest_counts_plan.md, step 2.3: the total coverage of the BigWig file of
## each sample of the pilot, with megadepth, to compare it with the published
## recount_qc (20_compare_auc.R). They must be equal if the file is the right one
## for the sample and it is complete.
##
## Writes processed-data/gencode_latest/19_bigwig_auc/auc.<task>.tsv: organism,
## source, project, sample, total coverage, megadepth errors, exit status, seconds
##
## Usage: sbatch 19_bigwig_auc.sh

set -e -o pipefail
echo "**** Job starts ****"
date
hostname
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
OUTDIR="${D}/19_bigwig_auc"
export SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
mkdir -p "${OUTDIR}"
export TMP=$(mktemp -d "${OUTDIR}/tmp.XXXXXX")
trap 'find "${TMP}" -delete' EXIT

get_auc() {
    local organism=$1 source=$2 project=$3 run=$4 where=$5 sample=$7 f t0 status=0 auc errors
    local id="${TMP}/${project}.${run}"
    t0=$(date +%s)
    f="${where}"
    if [[ -d "${where}" ]]; then
        f=$(find "${where}" -maxdepth 1 -name '*.all.bw' -size +0)
        if [[ -z "${f}" ]]; then
            f=$(find "${where}" -maxdepth 1 -name '*.all.bw.zst' -size +0)
            zstd -dcq "${f}" > "${id}.bw"
            f="${id}.bw"
        fi
    fi
    singularity exec -B "${TMP}" -B "$(dirname "${f}")" "${SIF}" /recount-unify/rejoin/megadepth120 "${f}" > "${id}.out" 2> "${id}.log" < /dev/null || status=$?
    auc=$(awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }' "${id}.out")
    errors=$(grep -ci error "${id}.log" || true)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${organism}" "${source}" "${project}" "${sample}" "${auc:-NA}" "${errors}" "${status}" "$(($(date +%s) - t0))" > "${id}.row"
    find "${TMP}" -name "${project}.${run}.*" ! -name '*.row' -delete
}
export -f get_auc

zcat "${D}/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n="${SLURM_ARRAY_TASK_MAX}" '
    NR == FNR { if (FNR > 1) k[$1 FS $2 FS $3]; next } ($1 FS $2 FS $3) in k && ++i % n == t % n' "${D}/15_list_samples/pilot.tsv" - > "${TMP}/list"
tr '\t' '\n' < "${TMP}/list" | xargs -d '\n' -n 7 -P "${SLURM_CPUS_PER_TASK}" bash -c 'get_auc "$@"' _
find "${TMP}" -name '*.row' -exec cat {} + | sort > "${TMP}/all"
[[ $(wc -l < "${TMP}/all") == $(wc -l < "${TMP}/list") ]] || { echo "Some samples are missing"; exit 1; }
mv "${TMP}/all" "${OUTDIR}/auc.${SLURM_ARRAY_TASK_ID}.tsv"
wc -l "${OUTDIR}/auc.${SLURM_ARRAY_TASK_ID}.tsv"
echo "**** Job ends ****"
date
