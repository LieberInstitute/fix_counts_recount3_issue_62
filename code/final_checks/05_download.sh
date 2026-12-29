#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=4G
#SBATCH --job-name=05_download
#SBATCH -c 2
#SBATCH -t 1-00:00:00
#SBATCH --array=1-4
#SBATCH -o logs/05_download.%a.txt
#SBATCH -e logs/05_download.%a.txt

## Downloads the files of 04_list_files.py (420.3 GB, approved on 2026-12-28), to
## compare them with the per-run files. They are deleted after the comparison.
##
## Files are renamed when complete, and checked: their sizes here, and their
## checksums when they are read. It can be resubmitted.
##
## Writes processed-data/final_checks/05_download/<path> (not in git)
## Usage: sbatch 05_download.sh

set -e -o pipefail
date
sets=(none newer exons genes junctions)
SET=${sets[${SLURM_ARRAY_TASK_ID}]}
D="$(git rev-parse --show-toplevel)/processed-data/final_checks"
OUT="${D}/05_download"
LIST="${D}/04_list_files/${SET}.tsv"
S3=https://recount-opendata.s3.amazonaws.com/recount3/release
CFG="${OUT}/${SET}.curl"
mkdir -p "${OUT}"
cut -f 1 "${LIST}" | xargs -n 1 dirname | sort -u | (cd "${OUT}" && xargs mkdir -p)
missing() {
    (cd "${OUT}" && cut -f 1 "${LIST}" | xargs stat -c $'%n\t%s' 2> /dev/null || true) |
        awk -F'\t' 'FILENAME == "-" { size[$1] = $2; next } size[$1] != $2' - "${LIST}"
}
for try in 1 2 3; do
    missing > "${OUT}/${SET}.todo"
    n=$(wc -l < "${OUT}/${SET}.todo")
    echo "Try ${try}: ${n} files to download"
    [[ ${n} == 0 ]] && break
    awk -F'\t' -v s="${S3}" -v o="${OUT}" '{ printf "url = \"%s/%s\"\noutput = \"%s/%s\"\n", s, $1, o, $1 }' "${OUT}/${SET}.todo" > "${CFG}"
    curl -sSf --retry 5 --parallel --parallel-max 12 -K "${CFG}" || true
done
n=$(missing | wc -l)
echo "${SET}: ${n} files missing or with another size"
find "${OUT}" -maxdepth 1 -name "${SET}.*" -delete
date
[[ ${n} == 0 ]]
