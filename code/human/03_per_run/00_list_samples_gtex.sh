#!/bin/bash

## List the samples of the recount3 GTEx projects (project, rail_id, run
## and GTEx sample id; the run is the SRA run accession, or the sample id for
## the 9,303 samples without one), for scanning their per-run files with
## 01_scan_runs.sh (SOURCE=gtex). Each sample has its per-run directory in
## one of two places in gtex_monorail_output/recount_pump_output:
## * 9,911 samples (including the 146 sequenced more than once, with external
##   ids ending in .2 or .3, and the 133 of STUDY_NA without a sample id) in
##   gtexv6/82/SRP012682/<last 2 characters>/<run accession>, with files
##   named <run accession>!SRP012682!hg38!sra.*
## * 9,303 samples in gtexv8/v8/gtexv8/<last 2 characters>/<sample id>, with
##   files named <sample id>!gtexv8!hg38!rsync.*
## The list comes from the local
## gtex_monorail_output/gtexv2.samples.tsv (the recount3 GTEx metadata), and
## is compared with the number of samples of each GTEx project in
## ../../../processed-data/human/01_published/00_list_projects/projects.tsv.
## Writes processed-data/human/03_per_run/00_list_samples/samples_gtex.tsv.gz.
##
## Usage: bash 00_list_samples_gtex.sh

set -e

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/human/03_per_run/00_list_samples"
META=$(readlink -f "${MAINDIR}/raw-data/recount3")/gtex_monorail_output/gtexv2.samples.tsv
PROJECTS="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
mkdir -p "${OUTDIR}"

awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "project\trail_id\trun\tsample_id"; next }
    { print $c["study"] "\t" $c["rail_id"] "\t" ($c["run_acc"] == "NA" ? $c["SAMPID"] : $c["run_acc"]) "\t" $c["SAMPID"] }' "${META}" |
    gzip -n > "${OUTDIR}/samples_gtex.tsv.gz"

echo "Samples: $(($(zcat "${OUTDIR}/samples_gtex.tsv.gz" | wc -l) - 1))"
echo "Projects: $(zcat "${OUTDIR}/samples_gtex.tsv.gz" | tail -n +2 | cut -f 1 | sort -u | wc -l)"
echo "Duplicated runs: $(zcat "${OUTDIR}/samples_gtex.tsv.gz" | tail -n +2 | cut -f 3 | sort | uniq -d | wc -l)"
echo "Projects whose number of samples differs from projects.tsv:"
zcat "${OUTDIR}/samples_gtex.tsv.gz" | tail -n +2 | cut -f 1 | sort | uniq -c | awk '{ print $2 "\t" $1 }' |
    awk -F'\t' 'NR == FNR { if (FNR == 1) { for (i = 1; i <= NF; i++) c[$i] = i; next }
        if ($c["file_source"] == "gtex") n[$c["project"]] = $c["n_samples"]; next }
        { seen[$1] = 1; if (n[$1] != $2) print $1 "\t" $2 "\t" n[$1] }
        END { for (p in n) if (!(p in seen)) print p "\tmissing\t" n[p] }' "${PROJECTS}" -
