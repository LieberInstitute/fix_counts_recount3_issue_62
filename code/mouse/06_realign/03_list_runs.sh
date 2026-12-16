#!/bin/bash

## List the runs that 02_unify/01_unify.sh left out (excluded_runs.tsv of
## every project in processed-data/mouse/02_unify/01_unify), to realign them with
## 04_realign_runs.sh. Run it interactively from this directory (it is
## quick): bash 03_list_runs.sh
## Output: processed-data/mouse/06_realign/03_list_runs/runs.tsv (project, run,
## reason), one array task of 04_realign_runs.sh per line after the header
set -e

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/03_list_runs"
mkdir -p "${OUTDIR}"

echo -e "project\trun\treason" > "${OUTDIR}/runs.tsv"
for f in "${MAINDIR}"/processed-data/mouse/02_unify/01_unify/*/*/excluded_runs.tsv; do
    project=$(basename "$(dirname "${f}")")
    awk -F'\t' -v p="${project}" 'NR > 1 { print p "\t" $1 "\t" $2 }' "${f}"
done | sort >> "${OUTDIR}/runs.tsv"
echo "Runs: $(($(wc -l < "${OUTDIR}/runs.tsv") - 1)) in $(tail -n +2 "${OUTDIR}/runs.tsv" | cut -f 1 | sort -u | wc -l) projects"
