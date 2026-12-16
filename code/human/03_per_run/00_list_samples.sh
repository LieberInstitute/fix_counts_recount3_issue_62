#!/bin/bash

## List the samples of the recount3 human SRA projects (project, rail_id and
## run) from the recount_project metadata of all of them (2.9 MB, from the AWS
## mirror), for scanning their per-run files in the backups with
## 01_scan_runs.sh. Writes
## processed-data/human/03_per_run/00_list_samples/samples_sra.tsv.gz.
##
## Usage: bash 00_list_samples.sh

set -e

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/human/03_per_run/00_list_samples"
URL="https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/metadata/sra.recount_project.MD.gz"
mkdir -p "${OUTDIR}"

curl -sSf --retry 5 "${URL}" | gzip -dc | awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "project\trail_id\trun"; next }
    { print $c["project"] "\t" $c["rail_id"] "\t" $c["external_id"] }' |
    gzip -n > "${OUTDIR}/samples_sra.tsv.gz"

echo "Samples: $(($(zcat "${OUTDIR}/samples_sra.tsv.gz" | wc -l) - 1))"
echo "Projects: $(zcat "${OUTDIR}/samples_sra.tsv.gz" | tail -n +2 | cut -f 1 | sort -u | wc -l)"
echo "Duplicated runs: $(zcat "${OUTDIR}/samples_sra.tsv.gz" | tail -n +2 | cut -f 3 | sort | uniq -d | wc -l)"
