#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=6G
#SBATCH --job-name=08_read_public
#SBATCH -c 1
#SBATCH -t 0-12:00:00
#SBATCH --array=1-150
#SBATCH -o logs/08_read_public.%A.%a.txt
#SBATCH -e logs/08_read_public.%A.%a.txt

## Checksums of the counts of each sample (fingerprint.c) in the public files downloaded
## with 05_download.sh. For the projects without per-run files, also in their new
## annotation files of the release.
##
## Checks that the md5 of each file is that of S3 (files uploaded in one part), and that
## each gzip file is complete.
##
## Usage: sbatch 08_read_public.sh <newer, exons, genes or junctions>
## Writes processed-data/final_checks/08_read_public/<set>.<task>.tsv.gz (not in git):
## * counts: path, rows (all, same or single, see 06_weights.py), sample, checksum, sum
## * junctions: path, column, junctions with reads and reads; column 0 has "rows columns
##   entries entries_found bad_entries"
## Files with problems: path and "ERROR"

set -e -o pipefail
SET=$1
date
MAIN="$(git rev-parse --show-toplevel)"
D="${MAIN}/processed-data/final_checks"
OUT="${D}/08_read_public"
IN="${D}/05_download"
R="${MAIN}/release/files"
W="${D}/06_weights"
N=${SLURM_ARRAY_TASK_COUNT}
mkdir -p "${OUT}"
TMP=$(mktemp -d "${OUT}/tmp.${SET}.${SLURM_ARRAY_TASK_ID}.XXXXXX")
gcc -O2 -o "${TMP}/fingerprint" fingerprint.c
count() { # path, file, kind of rows, rows file
    if zcat "$2" | "${TMP}/fingerprint" counts "$4" > "${TMP}/x"; then
        awk -v OFS='\t' -v p="$1" -v k="$3" '{ print p, k, $0 }' "${TMP}/x"
    else
        echo -e "$1\tERROR\t$3"
    fi
}
## Files from large to small, dealt to the tasks
sort -t $'\t' -k2,2nr -k1,1 "${D}/04_list_files/${SET}.tsv" |
    awk -F'\t' -v n="${N}" -v t="${SLURM_ARRAY_TASK_ID}" 'NR % n == t % n' > "${TMP}/list"
while IFS=$'\t' read -r path bytes etag; do
    f="${IN}/${path}"
    if [[ ${etag} != *-* && $(md5sum < "${f}" | cut -d ' ' -f 1) != "${etag}" ]]; then
        echo -e "${path}\tERROR\tmd5"
        continue
    fi
    if [[ ${path} == *.ID.gz ]]; then
        zcat "${f}" | awk -v OFS='\t' -v p="${path}" 'NR > 1 { print p, NR - 1, $1 }' || echo -e "${path}\tERROR\tgzip"
    elif [[ ${path} == *.MM.gz ]]; then
        if zcat "${f}" | "${TMP}/fingerprint" junctions > "${TMP}/x"; then
            awk -F'\t' -v OFS='\t' -v p="${path}" '/^#/ { print p, 0, $2 " " $3 " " $4 " " $5 " " $6; next } { print p, NR - 1, $1, $2 }' "${TMP}/x"
        else
            echo -e "${path}\tERROR\tread"
        fi
    else
        o=${path%%/*}
        a=${path%.gz}; a=${a##*.}
        t=gene; [[ ${path} == */exon_sums/* ]] && t=exon
        count "${path}" "${f}" all "${W}/${o}.${t}.${a}.rows"
        if [[ ${SET} == newer ]]; then
            count "${path}" "${f}" single "${W}/single.${o}.${t}.rows"
            new="${path/G026.gz/G050.gz}"; new="${new/M023.gz/M025.gz}"
            if [[ -e "${R}/${new}" ]]; then
                count "${path}" "${f}" same "${W}/same.${o}.${t}.old.rows"
                count "${new}" "${R}/${new}" same "${W}/same.${o}.${t}.new.rows"
            fi
        fi
    fi
done < "${TMP}/list" | gzip > "${TMP}/out"
mv "${TMP}/out" "${OUT}/${SET}.${SLURM_ARRAY_TASK_ID}.tsv.gz"
echo "$(wc -l < "${TMP}/list") files, $(zcat "${OUT}/${SET}.${SLURM_ARRAY_TASK_ID}.tsv.gz" | grep -c ERROR || true) errors"
find "${TMP}" -delete
date
