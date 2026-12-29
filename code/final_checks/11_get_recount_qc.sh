#!/bin/bash
## The public recount_qc files of the projects added after 2020, for 11_compare_mm.py: the
## ones that code/gencode_latest/22_get_recount_qc.sh didn't need.
## Usage: srun -p transfer --mem=2G bash 11_get_recount_qc.sh, after 11_compare_mm.py,
## which has to run again
set -e -o pipefail
P="$(git rev-parse --show-toplevel)/processed-data"
OUT="${P}/final_checks/11_get_recount_qc"
mkdir -p "${OUT}"
awk -F'\t' -v OFS='\t' '$4 ~ /no recount_qc/ { print $1, $2, $3 }' "${P}/final_checks/11_compare_mm/files.tsv" |
    while IFS=$'\t' read -r o s p; do
        echo "url = \"https://recount-opendata.s3.amazonaws.com/recount3/release/${o}/data_sources/${s}/metadata/${p: -2}/${p}/${s}.recount_qc.${p}.MD.gz\""
        echo "output = \"${OUT}/${o}.${s}.recount_qc.${p}.MD.gz\""
    done > "${OUT}/curl.cfg"
curl -sSf --retry 5 --parallel --parallel-max 12 -K "${OUT}/curl.cfg"
gzip -t "${OUT}"/*.gz
ls "${OUT}"/*.gz | wc -l
du -sh "${OUT}"
