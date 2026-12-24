#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=31_compare_pilot
#SBATCH -c 8
#SBATCH -t 0-02:00:00
#SBATCH -o logs/31_compare_pilot.%x.txt
#SBATCH -e logs/31_compare_pilot.%x.txt

## The count files by 30_count_all.sh of the projects of the pilot have to be the
## same as those by 16_count_projects.sh, other than the line with the date.
##
## Usage: sbatch -J test 31_compare_pilot.sh test, or -J all 31_compare_pilot.sh all

set -e -o pipefail
date
D="$(git rev-parse --show-toplevel)/processed-data/gencode_latest"
export NEW="${D}/30_count_all/$1" PILOT="${D}/16_count_projects/new"
compare() {
    [[ -f "${NEW}/$1" ]] || { echo "not made: $1"; return 0; }
    if cmp -s <(zcat "${PILOT}/$1" | sed 2d) <(zcat "${NEW}/$1" | sed 2d); then echo same; else echo "different: $1"; fi
}
export -f compare
cd "${PILOT}"
find human mouse -name '*.gz' | sort | xargs -P 8 -I{} bash -c 'compare "$1"' _ {} | sort | uniq -c
date
