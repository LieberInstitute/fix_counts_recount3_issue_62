#!/bin/bash

## List the samples of the recount3 TCGA projects (project, rail_id and run,
## the GDC file id), from the recount_project metadata of TCGA (0.3 MB, from
## the AWS mirror), for scanning their per-run files with 01_scan_runs.sh
## (SOURCE=tcga). Their per-run directories are in
## tcga_monorail_output/recount_pump_output/ga/tcga/<last 2 characters>/<run>,
## with files named <run>!tcga!hg38!gdc.*. Writes
## processed-data/human/03_per_run/00_list_samples/samples_tcga.tsv.gz.
##
## Usage: bash 00_list_samples_tcga.sh

set -e

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/human/03_per_run/00_list_samples"
URL="https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/tcga/metadata/tcga.recount_project.MD.gz"
TCGA=$(readlink -f "${MAINDIR}/raw-data/recount3")/tcga_monorail_output/recount_pump_output/ga/tcga
mkdir -p "${OUTDIR}"

curl -sSf --retry 5 "${URL}" | gzip -dc | awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "project\trail_id\trun"; next }
    { print $c["project"] "\t" $c["rail_id"] "\t" $c["external_id"] }' |
    gzip -n > "${OUTDIR}/samples_tcga.tsv.gz"

echo "Samples: $(($(zcat "${OUTDIR}/samples_tcga.tsv.gz" | wc -l) - 1))"
echo "Projects: $(zcat "${OUTDIR}/samples_tcga.tsv.gz" | tail -n +2 | cut -f 1 | sort -u | wc -l)"
echo "Duplicated runs: $(zcat "${OUTDIR}/samples_tcga.tsv.gz" | tail -n +2 | cut -f 3 | sort | uniq -d | wc -l)"
echo "Per-run directories at JHPCE: $(ls -d "${TCGA}"/*/* | wc -l)"
echo "Per-run directories of samples not in recount3:"
comm -13 <(zcat "${OUTDIR}/samples_tcga.tsv.gz" | tail -n +2 | cut -f 3 | sort) <(ls -d "${TCGA}"/*/* | xargs -n 1 basename | sort)
