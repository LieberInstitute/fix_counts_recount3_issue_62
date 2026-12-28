#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=33_check_samples
#SBATCH -c 8
#SBATCH -t 0-01:00:00
#SBATCH -o logs/33_check_samples.txt
#SBATCH -e logs/33_check_samples.txt

## Checks the files of 30_count_all.sh: every project of 29_list_tasks.sh has all its
## files, and their samples are the ones of the published recount_qc file of the
## project (22_get_recount_qc.sh). Lists the samples that are not in the new files, or
## not in the published ones.
##
## Writes processed-data/gencode_latest/33_check_samples/different.tsv: organism,
## source, project, sample, and new_only or published_only.
##
## Usage: sbatch 33_check_samples.sh

set -e -o pipefail
date
export D="$(git rev-parse --show-toplevel)/processed-data/gencode_latest"
OUTDIR="${D}/33_check_samples"
mkdir -p "${OUTDIR}"
export LC_ALL=C

## One line per file that is missing, and per sample that is only in one side
check() {
    local o=$1 s=$2 p=$3 n=$4 a f t ids="G050 R202611"
    [[ ${o} == human ]] || ids=M025
    local first=""
    for a in ${ids}; do for t in gene exon; do
        f="${D}/30_count_all/all/${o}/data_sources/${s}/${t}_sums/${p: -2}/${p}/${s}.${t}_sums.${p}.${a}.gz"
        [[ -s "${f}" ]] || { printf '%s\t%s\t%s\t%s\tmissing_file\n' "${o}" "${s}" "${p}" "${f##*/}"; continue; }
        h=$(zcat "${f}" 2> /dev/null | sed -n '3{p;q}' | cut -f 2- | tr '\t' '\n' | sort || true)
        [[ -n "${first}" ]] || first="${h}"
        [[ "${h}" == "${first}" && $(wc -l <<< "${h}") == "${n}" ]] || printf '%s\t%s\t%s\t%s\twrong_samples\n' "${o}" "${s}" "${p}" "${f##*/}"
    done; done
    comm -3 <(echo "${first}") <(zcat "${D}/22_get_recount_qc/${o}/${s}.recount_qc.${p}.MD.gz" |
        awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "external_id") c = i; next } { print $c }' | sort) |
        awk -F'\t' -v OFS='\t' -v k="${o}"$'\t'"${s}"$'\t'"${p}" '{ print k, ($1 != "" ? $1 : $2), ($1 != "" ? "new_only" : "published_only") }'
}
export -f check
tail -n +2 "${D}/29_list_tasks/all.tsv" | cut -f 2-5 | tr '\t' '\n' |
    xargs -P 8 -n 4 bash -c 'check "$@" || echo "failed: $*"' _ | sort > "${OUTDIR}/different.tsv"
cut -f 1,2,5 "${OUTDIR}/different.tsv" | sort | uniq -c
echo "Projects with the most:"
cut -f 1-3,5 "${OUTDIR}/different.tsv" | sort | uniq -c | sort -k1,1nr | awk 'NR <= 15'
date
