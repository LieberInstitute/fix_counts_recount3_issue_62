#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=4G
#SBATCH --job-name=05_download_SRR3647494
#SBATCH -c 1
#SBATCH -t 0-06:00:00
#SBATCH -o logs/05_download_SRR3647494.txt
#SBATCH -e logs/05_download_SRR3647494.txt

## Downloads the .sra file of SRR3647494 (4.9 GB) from SRA's public AWS bucket for
## 05_realign_SRR3647494.sh, and checks its size and S3 checksum
## (code/gencode_latest/s3_etag.py). ENA has its FASTQ files, but was too slow on
## 2026-12-23. This uses the transfer partition, which is for moving data only
## (https://jhpce.jhu.edu/slurm/partitions/): the reads are extracted later.
##
## Writes processed-data/human/07_realign/05_realign_SRR3647494/sra (not in git)
##
## Usage: sbatch 05_download_SRR3647494.sh

set -e -o pipefail
echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"
RUN=SRR3647494
BYTES=4893825429
URL="https://sra-pub-run-odp.s3.amazonaws.com/sra/${RUN}/${RUN}"
MAINDIR=$(git rev-parse --show-toplevel)
DIR="${MAINDIR}/processed-data/human/07_realign/05_realign_${RUN}/sra"
F="${DIR}/${RUN}.sra"
mkdir -p "${DIR}"
if [[ ! -f "${F}" ]]; then
    curl -sSf --retry 5 -D "${F}.headers" -o "${F}.part" "${URL}"
    date
    [[ $(stat -c %s "${F}.part") == "${BYTES}" ]] || { echo "Wrong size"; exit 1; }
    etag=$(tr -d '\r"' < "${F}.headers" | awk 'tolower($1) == "etag:" { print $2 }')
    python3 "${MAINDIR}/code/gencode_latest/s3_etag.py" "${F}.part" "${etag}"
    mv "${F}.part" "${F}"
    find "${F}.headers" -delete
fi
ls -l "${F}"
echo "**** Job ends ****"
date
