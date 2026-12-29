#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=2G
#SBATCH --job-name=09_download_SRR6040024
#SBATCH -c 1
#SBATCH -t 0-04:00:00
#SBATCH -o logs/09_download_SRR6040024.txt
#SBATCH -e logs/09_download_SRR6040024.txt

## Downloads the .sra file of SRR6040024 (SRP117703, 738 MB, approved on 2026-12-28).
## 01_scan_sjout.sh found that its STAR junction file is cut off in chr11.
## Writes processed-data/final_checks/09_realign_SRR6040024 (the .sra is not in git), with
## runs.tsv for code/mouse/06_realign/04_realign_runs.sh
## Usage: sbatch 09_download_SRR6040024.sh

set -e -o pipefail
date
RUN=SRR6040024
MAINDIR=$(git rev-parse --show-toplevel)
DIR="${MAINDIR}/processed-data/final_checks/09_realign_${RUN}"
mkdir -p "${DIR}"
F="${DIR}/${RUN}.sra"
curl -sSf --retry 5 -D "${F}.headers" -o "${F}.part" "https://sra-pub-run-odp.s3.amazonaws.com/sra/${RUN}/${RUN}"
[[ $(stat -c %s "${F}.part") == 738115919 ]] || { echo "Wrong size"; exit 1; }
etag=$(tr -d '\r"' < "${F}.headers" | awk 'tolower($1) == "etag:" { print $2 }')
python3 "${MAINDIR}/code/gencode_latest/s3_etag.py" "${F}.part" "${etag}"
mv "${F}.part" "${F}"
find "${F}.headers" -delete
echo -e "project\trun\treason\nSRP117703\t${RUN}\tsjout cut off in chr11 (72469 lines); bamcount_jx has 62354 reads with junctions in later chromosomes from chr1 to chrM" > "${DIR}/runs.tsv"
date
