#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=00_download_published
#SBATCH -c 8
#SBATCH -t 1-00:00:00
#SBATCH -o logs/00_download_published.txt
#SBATCH -e logs/00_download_published.txt
#SBATCH --mail-type=ALL

## Phase 2 of human_plan.md: download the published exon sums of the 6
## annotations of the 467 tranche 4 projects with affected samples (2,802
## files, 74.5 GB), so 02_make_exon_sums.R can use their layout and compare
## every new value with the published one.
##
## Reads processed-data/human/05_fix_exons/00_download_published/sizes.tsv
## (url and size from HEAD requests, made on 2026-12-18) and writes the files
## to processed-data/human/05_fix_exons/published/<lo>/<project>/ (not in
## git). Files already downloaded with the right size and that gzip can read
## are skipped, so the job can be rerun.
##
## Writes processed-data/human/05_fix_exons/00_download_published/status.tsv:
## one row per file, with its status (ok, or what failed).
##
## Usage: sbatch 00_download_published.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
DIR="${MAINDIR}/processed-data/human/05_fix_exons"
mkdir -p "${DIR}/published"
export DIR

get_file() {
    local url=$1 size=$2
    local rel=${url#*/exon_sums/}
    local f="${DIR}/published/${rel%/*}/${url##*/}"
    mkdir -p "${f%/*}"
    if [[ -f "${f}" && $(stat -c %s "${f}") == "${size}" ]] && gzip -t "${f}" 2> /dev/null; then
        echo -e "${url}\tok"
        return
    fi
    if ! curl -sSf --retry 5 --retry-delay 10 -o "${f}.tmp" "${url}" 2> /dev/null; then
        echo -e "${url}\tcurl_failed"
        return
    fi
    if [[ $(stat -c %s "${f}.tmp") != "${size}" ]]; then
        echo -e "${url}\tsize_differs"
    elif ! gzip -t "${f}.tmp" 2> /dev/null; then
        echo -e "${url}\tgzip_failed"
    else
        mv "${f}.tmp" "${f}"
        echo -e "${url}\tok"
    fi
}
export -f get_file

parallel -j "${SLURM_CPUS_PER_TASK:-4}" --colsep '\t' get_file {1} {2} :::: "${DIR}/00_download_published/sizes.tsv" |
    sort > "${DIR}/00_download_published/status.tsv"
cut -f2 "${DIR}/00_download_published/status.tsv" | sort | uniq -c

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.5
