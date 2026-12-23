#!/bin/bash

## List the 237 mouse runs whose all.bw file is empty or all zeros both in the
## backups at JHPCE and in the recount3 files on S3 (found on 2026-12-22 with
## code/gencode_latest/11_check_downloads.sh), to realign them with
## 04_realign_runs.sh. Their other 2020 files are fine. Run it interactively
## from this directory: bash 10_list_broken_bigwigs.sh
## Output: processed-data/mouse/06_realign/10_list_broken_bigwigs/runs.tsv
## (project, run, reason, and the bytes of the .sra file), one array task of
## 04_realign_runs.sh per line after the header. Then:
##   sbatch --array=1-237%20 -o logs/04_realign_runs.bigwigs.%a.txt \
##     -e logs/04_realign_runs.bigwigs.%a.txt \
##     --export=ALL,RUNS_FILE=<full path of runs.tsv> 04_realign_runs.sh
set -e -o pipefail

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/10_list_broken_bigwigs"
mkdir -p "${OUTDIR}"

sra_bytes() {
    local bytes
    bytes=$(curl -sfI --retry 5 "https://sra-pub-run-odp.s3.amazonaws.com/sra/$2/$2" | tr -d '\r' |
        awk 'tolower($1) == "content-length:" { print $2 }')
    echo -e "$1\t$2\tbroken all.bw\t${bytes:-NA}"
}
export -f sra_bytes
{
    echo -e "project\trun\treason\tsra_bytes"
    awk -F'\t' 'NR > 1 && $7 == "yes" { print $3; print $4 }' \
        "${MAINDIR}/processed-data/gencode_latest/10_download_bigwigs/not_ok.tsv" |
        xargs -n 2 -P 8 bash -c 'sra_bytes "$@"' _ | sort
} > "${OUTDIR}/runs.tsv"
awk -F'\t' 'NR > 1 { n++; b += $4; p[$1] = 1; if ($4 == "NA") na++ } END { print n, "runs,", length(p), "projects,", b / 1e9, "GB of .sra files,", na + 0, "not found" }' "${OUTDIR}/runs.tsv"
