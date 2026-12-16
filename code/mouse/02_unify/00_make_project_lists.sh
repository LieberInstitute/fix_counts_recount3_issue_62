#!/bin/bash

## Make the lists of recount3 projects to re-unify. Run it interactively from
## this directory (it is quick): bash 00_make_project_lists.sh
set -e

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists"
mkdir -p "${OUTDIR}"

## The recount3 mouse projects affected by
## https://github.com/LieberInstitute/recount3/issues/62
## as listed at recount3 commit 5d98db8a7e104ea3680a5f0c89ebbf5b10231489
RECOUNT3_COMMIT="5d98db8a7e104ea3680a5f0c89ebbf5b10231489"
curl -sSfL -o "${OUTDIR}/wrong_counts_projects.csv" \
    "https://raw.githubusercontent.com/LieberInstitute/recount3/${RECOUNT3_COMMIT}/inst/extdata/wrong_counts_projects.csv"

## All affected projects (all are mouse projects from data_sources/sra)
awk -F',' 'NR > 1 && $1 == "mouse" && $2 == "data_sources/sra" { print $3 }' \
    "${OUTDIR}/wrong_counts_projects.csv" > "${OUTDIR}/projects_all.txt"

## SRP150473 has 28,650 samples, 12 times more than any pilot project, so it
## runs on its own (projects_large.txt) after all the others
## (projects_main.txt), with more memory
grep -vx "SRP150473" "${OUTDIR}/projects_all.txt" > "${OUTDIR}/projects_main.txt"
echo "SRP150473" > "${OUTDIR}/projects_large.txt"

## The project reported in the issue, used for testing
echo "SRP170963" > "${OUTDIR}/projects_test.txt"

wc -l "${OUTDIR}"/projects_*.txt
