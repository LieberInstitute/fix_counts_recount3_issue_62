#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=21_all_auc
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH --array=1-400%25
#SBATCH -o logs/21_all_auc.%a.txt
#SBATCH -e logs/21_all_auc.%a.txt

## gencode_latest_counts_plan.md, before phase 3: as 19_bigwig_auc.sh, for all the
## samples with a BigWig file (778,571), to find the files that are damaged or not
## the ones of their samples before the full run (23_compare_all_auc.R).
##
## Writes processed-data/gencode_latest/21_all_auc/auc.<task>.tsv (not in git):
## organism, source, project, sample, total coverage, megadepth errors, exit status,
## seconds. The samples are processed in blocks of 25, and finished blocks are
## kept, so tasks that stop can be run again.
##
## Usage: sbatch 21_all_auc.sh (the number of tasks has to be 400)

set -e -o pipefail
echo "**** Job starts ****"
date
hostname
module load singularity/3.11.4
N_TASKS=400
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
OUTDIR="${D}/21_all_auc"
OUT="${OUTDIR}/auc.${SLURM_ARRAY_TASK_ID}.tsv"
[[ ! -f "${OUT}" ]] || { echo "Already done"; exit 0; }
export SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
export TMP="${OUTDIR}/tmp.${SLURM_ARRAY_TASK_ID}"
mkdir -p "${TMP}"

get_auc() {
    local organism=$1 source=$2 project=$3 run=$4 where=$5 sample=$7 f t0 status=0 auc errors
    local id="${TMP}/${project}.${run}"
    t0=$(date +%s)
    f="${where}"
    if [[ -d "${where}" ]]; then
        f=$(find "${where}" -maxdepth 1 -name '*.all.bw' -size +0)
        if [[ -z "${f}" ]]; then
            f=$(find "${where}" -maxdepth 1 -name '*.all.bw.zst' -size +0)
            zstd -dcq "${f}" > "${id}.bw" || status=99
            f="${id}.bw"
        fi
    fi
    if [[ ${status} == 0 ]]; then
        singularity exec -B "${TMP}" -B "$(dirname "${f}")" "${SIF}" /recount-unify/rejoin/megadepth120 "${f}" > "${id}.out" 2> "${id}.log" < /dev/null || status=$?
    else
        : > "${id}.out"
        : > "${id}.log"
    fi
    auc=$(awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }' "${id}.out")
    errors=$(grep -ci error "${id}.log" || true)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${organism}" "${source}" "${project}" "${sample}" "${auc:-NA}" "${errors}" "${status}" "$(($(date +%s) - t0))"
    find "${id}.bw" "${id}.out" "${id}.log" -delete 2> /dev/null || true
}
do_block() {
    local block=$1 row
    [[ -f "${block}.done" ]] && return 0
    while IFS= read -r row; do
        IFS=$'\t' read -r -a x <<< "${row}"
        get_auc "${x[@]}"
    done < "${block}" > "${block}.part"
    [[ $(wc -l < "${block}.part") == $(wc -l < "${block}") ]] || { echo "Failed: ${block}"; return 1; }
    mv "${block}.part" "${block}.done"
}
export -f get_auc do_block

zcat "${D}/15_list_samples/bigwigs.tsv.gz" | awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" 'NR > 1 && NR % n == t % n' > "${TMP}/list"
split -l 25 -a 4 -d "${TMP}/list" "${TMP}/block."
find "${TMP}" -name 'block.????' | sort | xargs -n 1 -P "${SLURM_CPUS_PER_TASK}" bash -c 'do_block "$1"' _
find "${TMP}" -name 'block.*.done' | sort | xargs cat > "${OUT}.part"
[[ $(wc -l < "${OUT}.part") == $(wc -l < "${TMP}/list") ]] || { echo "Some samples are missing"; exit 1; }
mv "${OUT}.part" "${OUT}"
find "${TMP}" -delete
wc -l "${OUT}"
echo "**** Job ends ****"
date
