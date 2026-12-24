#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=02_fix_intron_name
#SBATCH -c 16
#SBATCH -t 0-01:00:00
#SBATCH -o logs/02_fix_intron_name.txt
#SBATCH -e logs/02_fix_intron_name.txt

## The recount_qc files of 10,088 mouse projects have a typo in a column name:
## Iintron_sum_% instead of intron_sum_%, the name in the files of the other 28 mouse
## projects and of all the human projects. The values are right. 23 of the 28 are not
## in 22_get_recount_qc, because they have no BigWig files: they were checked apart.
##
## 02_fix_intron_name.py writes the files with the right name. The SRP150473 file is
## made from the one by 01_fix_auc.sh, so it has both fixes and replaces it in the
## release. Then this script puts the typo back into the new files, which must give
## the original files.
##
## Writes processed-data/mouse/07_fix_auc/02_fix_intron_name/files.tsv and release
## (not in git)
##
## Usage: sbatch 02_fix_intron_name.sh

set -e -o pipefail
date
MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/07_fix_auc/02_fix_intron_name"
mkdir -p "${OUTDIR}/release"
python3 02_fix_intron_name.py "${MAINDIR}"

## An independent check: one line per file, "same" or "different"
check() {
    while [[ $# -gt 0 ]]; do
        if cmp -s <(zcat "$1") <(zcat "$2" | sed '1s/\tintron_sum_%\t/\tIintron_sum_%\t/') &&
            [[ $(zcat "$2" | sed -n 1p | tr '\t' '\n' | grep -cx 'intron_sum_%') == 1 ]]; then
            echo same
        else
            echo "different $2"
        fi
        shift 2
    done
}
export -f check
tail -n +2 "${OUTDIR}/files.tsv" | awk -F'\t' -v m="${MAINDIR}/" '$3 == "fixed" { print m $4; print m $5 }' |
    xargs -P 16 -n 100 bash -c 'check "$@"' _ > "${OUTDIR}/check.tmp"
sort "${OUTDIR}/check.tmp" | uniq -c
n=$(awk -F'\t' '$3 == "fixed"' "${OUTDIR}/files.tsv" | wc -l)
[[ $(grep -cx same "${OUTDIR}/check.tmp") == "${n}" ]]
[[ $(find "${OUTDIR}/release" -type f | wc -l) == "${n}" ]]
find "${OUTDIR}/check.tmp" -delete
echo "${n} files are the same as the original ones, other than the column name"
du -sh --apparent-size "${OUTDIR}/release"
date
