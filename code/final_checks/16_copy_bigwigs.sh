#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=2G
#SBATCH --job-name=16_copy_bigwigs
#SBATCH -c 1
#SBATCH -t 0-01:00:00
#SBATCH -o logs/16_copy_bigwigs.txt
#SBATCH -e logs/16_copy_bigwigs.txt

## The public BigWig files of 7 runs are of another alignment of the same reads than their
## counts and recount_qc (15_other_attempts.py). Copies the ones of the alignment with the
## coverage of recount_qc, with the layout of recount3, to release them.
##
## Usage: sbatch 16_copy_bigwigs.sh
## Writes processed-data/final_checks/16_copy_bigwigs/release (not in git)

set -e -o pipefail
date
P="$(git rev-parse --show-toplevel)/processed-data/final_checks"
tail -n +2 "${P}/15_other_attempts/different.tsv" | cut -f 5,10 | while IFS=$'\t' read -r path f; do
    to="${P}/16_copy_bigwigs/release/${path}"
    mkdir -p "$(dirname "${to}")"
    cp "${f}" "${to}"
    cmp "${f}" "${to}"
    ls -s "${to}"
done
echo "$(find "${P}/16_copy_bigwigs/release" -name '*.bw' | wc -l) files"
date
