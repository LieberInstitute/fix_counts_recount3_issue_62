#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=8G
#SBATCH --job-name=08_metadata_rows
#SBATCH -c 4
#SBATCH -t 0-02:00:00
#SBATCH -o logs/08_metadata_rows.txt
#SBATCH -e logs/08_metadata_rows.txt

## recount3::read_metadata() merges the metadata files of a project, and only keeps the
## samples that are in all of them. Lists the SRA samples of the recount_qc files that
## are not in the public recount_pred or recount_seq_qc files. If other samples of the
## project are, create_rse() drops them (1,754 samples of 59 projects, until recount3
## 1.24.22 and 1.25.25). If the file has no samples, it ignores the file (11,383 samples of
## 364 projects). Not every project has these 2 files. They are small (about 0.5 KB each).
##
## Writes processed-data/release/08_metadata_rows/missing.tsv: organism, project,
## sample, and file without it
##
## Usage: sbatch 08_metadata_rows.sh

set -e -o pipefail
date
P="$(git rev-parse --show-toplevel)/processed-data"
export QC="${P}/gencode_latest/22_get_recount_qc"
OUT="${P}/release/08_metadata_rows"
mkdir -p "${OUT}"
export TMP=$(mktemp -d)
trap 'find "${TMP}" -delete' EXIT
S3=https://recount-opendata.s3.amazonaws.com/recount3/release
awk -F'\t' '$2 == "sra" { print $1, $3 }' "${P}/gencode_latest/15_list_samples/projects.tsv" > "${TMP}/projects"
while read -r o p; do for k in recount_pred recount_seq_qc; do
    printf 'url = "%s"\noutput = "%s"\n' "${S3}/${o}/data_sources/sra/metadata/${p: -2}/${p}/sra.${k}.${p}.MD.gz" "${TMP}/${o}.${k}.${p}.gz"
done; done < "${TMP}/projects" > "${TMP}/curl"
curl -sS --retry 3 --parallel --parallel-max 32 -w '%{http_code}\n' -K "${TMP}/curl" | sort | uniq -c
one() {
    local o=$1 p=$2 k f
    ids() { zcat "$1" | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "external_id") c = i; next } { print $c }' | LC_ALL=C sort; }
    for k in recount_pred recount_seq_qc; do
        f="${TMP}/${o}.${k}.${p}.gz"
        ## A missing file is an XML message
        gzip -t "${f}" 2> /dev/null || continue
        LC_ALL=C comm -23 <(ids "${QC}/${o}/sra.recount_qc.${p}.MD.gz") <(ids "${f}") | awk -v OFS='\t' -v o="${o}" -v p="${p}" -v k="${k}" '{ print o, p, $1, k }'
    done
}
export -f one
{
    echo -e "organism\tproject\tsample\tnot_in"
    xargs -P 8 -n 2 bash -c 'one "$@"' _ < "${TMP}/projects" | LC_ALL=C sort
} > "${OUT}/missing.tsv"
tail -n +2 "${OUT}/missing.tsv" | cut -f1,4 | sort | uniq -c
echo "Projects:"
tail -n +2 "${OUT}/missing.tsv" | cut -f1,2,4 | sort -u | cut -f1,3 | sort | uniq -c
date
