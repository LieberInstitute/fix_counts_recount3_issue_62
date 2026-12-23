#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=4G
#SBATCH --job-name=22_get_recount_qc
#SBATCH -c 2
#SBATCH -t 0-12:00:00
#SBATCH -o logs/22_get_recount_qc.txt
#SBATCH -e logs/22_get_recount_qc.txt

## Downloads the published recount_qc metadata of every project with BigWig files
## (15_list_samples.sh; 18,869 small files), for 23_compare_all_auc.R.
##
## Writes processed-data/gencode_latest/22_get_recount_qc/<organism> (not in git),
## and failed.tsv. Files that exist are not downloaded again.
##
## Usage: sbatch 22_get_recount_qc.sh

set -e -o pipefail
date
D="$(git rev-parse --show-toplevel)/processed-data/gencode_latest"
OUTDIR="${D}/22_get_recount_qc"
mkdir -p "${OUTDIR}/human" "${OUTDIR}/mouse"
S3=https://recount-opendata.s3.amazonaws.com/recount3/release
for i in 1 2 3; do
    awk -F'\t' '{ print $1, $2, $3 }' "${D}/15_list_samples/projects.tsv" | while read -r o s p; do
        f="${OUTDIR}/${o}/${s}.recount_qc.${p}.MD.gz"
        [[ -s "${f}" ]] || printf 'url = "%s"\noutput = "%s"\n' "${S3}/${o}/data_sources/${s}/metadata/${p: -2}/${p}/${f##*/}" "${f}"
    done > "${OUTDIR}/curl.txt"
    [[ -s "${OUTDIR}/curl.txt" ]] || break
    echo "Try ${i}: $(($(wc -l < "${OUTDIR}/curl.txt") / 2)) files"
    curl -sSf --retry 3 --parallel --parallel-max 16 -K "${OUTDIR}/curl.txt" 2>&1 | sort | uniq -c | head || true
done
awk '/^url/ { gsub(/"/, "", $3); print $3 }' "${OUTDIR}/curl.txt" | while read -r u; do
    o=$(cut -d/ -f6 <<< "${u}")
    [[ -s "${OUTDIR}/${o}/${u##*/}" ]] || echo "${u}"
done > "${OUTDIR}/failed.tsv"
find "${OUTDIR}/curl.txt" -delete
find "${OUTDIR}" -name '*.MD.gz' | xargs -n 100 -P 2 gzip -t
echo "$(find "${OUTDIR}" -name '*.MD.gz' | wc -l) files, $(wc -l < "${OUTDIR}/failed.tsv") failed"
du -sh "${OUTDIR}"
date
