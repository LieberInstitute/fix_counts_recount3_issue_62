#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=09_download
#SBATCH -c 4
#SBATCH -t 0-12:00:00
#SBATCH --array=1-10
#SBATCH -o logs/09_download.%a.txt
#SBATCH -e logs/09_download.%a.txt

## Downloads the published files of the projects to remake (08_fix_sizes.sh, 2,712
## files, 50.4 GB), and checks their sizes and S3 checksums
## (code/gencode_latest/s3_etag.py). Those of the tranche 4 projects were
## downloaded by code/human/05_fix_exons/00_download_published.sh.
##
## Writes processed-data/chr_sums/09_download/<organism> (not in git). Files that
## exist are not downloaded again.
##
## Usage: sbatch 09_download.sh

set -e -o pipefail
echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/chr_sums"
export OUTDIR="${D}/09_download"
export ETAG="${MAINDIR}/code/gencode_latest/s3_etag.py"
mkdir -p "${OUTDIR}/human" "${OUTDIR}/mouse"

get_file() {
    local organism=$1 bytes=$2 url=$3 file i etag
    file="${OUTDIR}/${organism}/${url##*/}"
    [[ -s "${file}" ]] && return 0
    for i in 1 2 3; do
        if curl -sSf --retry 5 -D "${file}.headers" -o "${file}.part" "${url}" < /dev/null; then
            etag=$(tr -d '\r"' < "${file}.headers" | awk 'tolower($1) == "etag:" { print $2 }')
            if [[ $(stat -c %s "${file}.part") == "${bytes}" ]] && python3 "${ETAG}" "${file}.part" "${etag}"; then
                mv "${file}.part" "${file}"
                find "${file}.headers" -delete
                return 0
            fi
        fi
    done
    echo "Failed: ${file##*/}"
    return 1
}
export -f get_file
awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n="${SLURM_ARRAY_TASK_MAX}" 'NR % n == t % n { print $1; print $6; print $7 }' "${D}/08_fix_sizes/sizes.tsv" |
    xargs -n 3 -P "${SLURM_CPUS_PER_TASK}" bash -c 'get_file "$@"' _
echo "**** Job ends ****"
date
