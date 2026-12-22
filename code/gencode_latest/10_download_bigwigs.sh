#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=10_download_bigwigs
#SBATCH -c 8
#SBATCH -t 4-00:00:00
#SBATCH --array=1-4
#SBATCH -o logs/10_download_bigwigs.%a.txt
#SBATCH -e logs/10_download_bigwigs.%a.txt

## gencode_latest_counts_plan.md, step 1.2: downloads the all.bw files found on
## S3 by 04_list_missing_urls.sh (14,945 files, 1.28 TB) for the samples without
## a BigWig file at JHPCE. Each file is checked by its size, its S3 checksum
## (ETag, see s3_etag.py) and the BigWig magic number, and only then gets its
## final name. Files that are already there are skipped, so the job can be
## submitted again to get the ones that failed.
##
## Writes, in processed-data/gencode_latest/10_download_bigwigs:
## * bigwigs/<organism>/<source>/<project>/<file> (not in git)
## * status.<task>.tsv: organism, source, project, run, bytes, status, file
##
## Usage: sbatch 10_download_bigwigs.sh, then 11_check_downloads.sh

set -e -o pipefail

echo "**** Job starts ****"
date
hostname

MAINDIR=$(git rev-parse --show-toplevel)
URLS="${MAINDIR}/processed-data/gencode_latest/04_list_missing_urls/urls.tsv.gz"
export OUTDIR="${MAINDIR}/processed-data/gencode_latest/10_download_bigwigs"
export ETAG="${MAINDIR}/code/gencode_latest/s3_etag.py"
mkdir -p "${OUTDIR}/bigwigs"

get_bigwig() {
    local organism=$1 source=$2 project=$3 run=$4 bytes=$5 url=$6
    local dir="${OUTDIR}/bigwigs/${organism}/${source}/${project}"
    local file="${dir}/$(basename "${url}")" status="failed" i etag magic
    mkdir -p "${dir}"
    if [[ -s "${file}" && $(stat -c %s "${file}") == "${bytes}" ]]; then
        status="ok"
    else
        for i in 1 2 3 4 5; do
            if curl -sSf --connect-timeout 30 --speed-limit 1000 --speed-time 120 -C - \
                -D "${file}.headers" -o "${file}.part" "${url}" < /dev/null; then
                etag=$(tr -d '\r"' < "${file}.headers" | awk 'tolower($1) == "etag:" { e = $2 } END { print e }')
                magic=$(head -c 4 "${file}.part" | od -An -tx1 | tr -d ' \n')
                if [[ $(stat -c %s "${file}.part") != "${bytes}" ]]; then
                    status="wrong size"
                elif [[ "${magic}" != "26fc8f88" ]]; then
                    status="not a BigWig file"
                elif ! python3 "${ETAG}" "${file}.part" "${etag}"; then
                    status="wrong checksum"
                else
                    mv "${file}.part" "${file}"
                    status="ok"
                    break
                fi
                ## start over
                mv "${file}.part" "${file}.bad"
            fi
            sleep $((i * 10))
        done
        find "${file}.headers" -delete 2> /dev/null || true
        [[ "${status}" == "ok" ]] && { find "${file}.bad" -delete 2> /dev/null || true; }
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${organism}" "${source}" "${project}" "${run}" "${bytes}" "${status}" "${file}"
}
export -f get_bigwig

zcat "${URLS}" | awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n=4 '
    NR > 1 && $5 == 200 { if (k++ % n == t - 1) { print $1; print $2; print $3; print $4; print $6; print $7 } }' |
    xargs -d '\n' -n 6 -P 8 bash -c 'get_bigwig "$@"' _ > "${OUTDIR}/status.${SLURM_ARRAY_TASK_ID}.tsv"
cut -f1,2,6 "${OUTDIR}/status.${SLURM_ARRAY_TASK_ID}.tsv" | sort | uniq -c

echo "**** Job ends ****"
date
