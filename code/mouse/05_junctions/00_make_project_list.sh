#!/bin/bash

## List the projects whose published junction files are missing samples that
## have junctions in their STAR files, from the results of
## ../04_explore/02_junction_samples.sh. Run it interactively from this
## directory (it is quick): bash 00_make_project_list.sh
set -e

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/05_junctions/00_make_project_list"
mkdir -p "${OUTDIR}"

## Column 6 of summary.tsv: n_missing_with_junctions
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["n_missing_with_junctions"] > 0 { print $col["project"] }' \
    "${MAINDIR}/processed-data/mouse/04_explore/02_junction_samples/summary.tsv" |
    sort > "${OUTDIR}/projects_junctions.txt"
wc -l "${OUTDIR}/projects_junctions.txt"
