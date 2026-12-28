#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=36_added_auc
#SBATCH -c 8
#SBATCH -t 0-01:00:00
#SBATCH -o logs/36_added_auc.txt
#SBATCH -e logs/36_added_auc.txt

## The total coverage of the BigWig files of the 38 mouse samples that
## 15_list_samples.sh added after 21_all_auc.sh ran, with its format, compared with
## recount_qc. Also the public BigWig files: their size against ours.
##
## Writes processed-data/gencode_latest/21_all_auc/auc.added.tsv (not in git) and
## 36_added_auc/added.tsv: project, run, from, size, size of the public file, total
## coverage, total in recount_qc, and megadepth errors
##
## Usage: sbatch 36_added_auc.sh, after 15_list_samples.sh

set -e -o pipefail
date
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
export D="${MAINDIR}/processed-data/gencode_latest"
export SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
OUTDIR="${D}/36_added_auc"
mkdir -p "${OUTDIR}"
export TMP=$(mktemp -d)
one() {
    local p=$1 r=$2 where=$3 from=$4 f auc status=0 qc size
    f=$(ls "${where}"/*.all.bw)
    singularity exec -B "${TMP}" -B "${where}" "${SIF}" /recount-unify/rejoin/megadepth120 "${f}" > "${TMP}/${r}.out" 2> "${TMP}/${r}.log" < /dev/null || status=$?
    auc=$(awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }' "${TMP}/${r}.out")
    errors=$(grep -ci error "${TMP}/${r}.log" || true)
    printf 'mouse\tsra\t%s\t%s\t%s\t%s\t%s\t0\n' "${p}" "${r}" "${auc:-NA}" "${errors}" "${status}" > "${TMP}/${r}.auc"
    qc=$(zcat "${D}/22_get_recount_qc/mouse/sra.recount_qc.${p}.MD.gz" | awk -F'\t' -v r="${r}" 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next } $h["external_id"] == r { print $h["bc_auc.all_reads_all_bases"] }')
    size=$(curl -sI --retry 3 "https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/base_sums/${p: -2}/${p}/${r: -2}/sra.base_sums.${p}_${r}.ALL.bw" | tr -d '\r' | awk 'tolower($1) == "content-length:" { print $2 }')
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${p}" "${r}" "${from}" "$(stat -L -c %s "${f}")" "${size:-NA}" "${auc:-NA}" "${qc}" "${errors}" > "${TMP}/${r}.row"
}
export -f one
zcat "${D}/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' 'NR == FNR { a[$2]; next } $1 == "mouse" && $4 in a { print $3; print $4; print $5; print $6 }' "${D}/15_list_samples/added.tsv" - |
    xargs -d '\n' -P 8 -n 4 bash -c 'one "$@"' _
cat "${TMP}"/*.auc > "${D}/21_all_auc/auc.added.tsv"
{ echo -e "project\trun\tfrom\tsize\tpublic_size\ttotal\trecount_qc\terrors"; cat "${TMP}"/*.row; } > "${OUTDIR}/added.tsv"
cat "${OUTDIR}/added.tsv"
find "${TMP}" -type f -name '*RR*' -delete
date
