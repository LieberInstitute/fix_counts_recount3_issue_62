#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=4G
#SBATCH --job-name=25_download_sra
#SBATCH -c 4
#SBATCH -t 0-12:00:00
#SBATCH -o logs/25_download_sra.%j.txt
#SBATCH -e logs/25_download_sra.%j.txt

## Downloads the .sra files of the runs of 24_list_damaged.sh from SRA's public AWS
## bucket, and checks their sizes and S3 checksums (s3_etag.py). Uses the transfer
## partition, which is only for moving data.
##
## Writes processed-data/gencode_latest/25_download_sra/<run>.sra (not in git; 26_realign.sh
## deletes them). Skips the runs that are already downloaded or realigned.
##
## Usage: sbatch 25_download_sra.sh

set -e -o pipefail
date
MAINDIR=$(git rev-parse --show-toplevel)
export D="${MAINDIR}/processed-data/gencode_latest"
export ETAG="${MAINDIR}/code/gencode_latest/s3_etag.py"
mkdir -p "${D}/25_download_sra"
get_run() {
    local organism=$1 project=$2 run=$3 bytes=$5 i etag
    local f="${D}/25_download_sra/${run}.sra"
    [[ -f "${f}" || -f "${D}/26_realign/${organism}/${project}/${run}/realigned_att0.done" ]] && return 0
    for i in 1 2 3; do
        if curl -sSf --retry 5 -D "${f}.headers" -o "${f}.part" "https://sra-pub-run-odp.s3.amazonaws.com/sra/${run}/${run}" < /dev/null; then
            etag=$(tr -d '\r"' < "${f}.headers" | awk 'tolower($1) == "etag:" { print $2 }')
            if [[ $(stat -c %s "${f}.part") == "${bytes}" ]] && python3 "${ETAG}" "${f}.part" "${etag}"; then
                mv "${f}.part" "${f}"
                find "${f}.headers" -delete
                echo "${run}: ${bytes} bytes"
                return 0
            fi
        fi
    done
    echo "FAILED: ${run}"
    return 1
}
export -f get_run
tr '\t' '\n' < "${D}/24_list_damaged/runs.tsv" | xargs -d '\n' -n 5 -P "${SLURM_CPUS_PER_TASK}" bash -c 'get_run "$@"' _
date
