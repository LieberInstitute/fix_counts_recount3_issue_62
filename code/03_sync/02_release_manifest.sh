#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=02_release_manifest
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o logs/02_release_manifest.txt
#SBATCH -e logs/02_release_manifest.txt
#SBATCH --mail-type=ALL

## Collect the files written by 01_sync_to_recount3.R for all projects into one
## list for uploading them to the recount3 mirrors (AWS S3 and IDIES), and check
## their md5 sums.
##
## Outputs in processed-data/03_sync/02_release_manifest/:
## * release_files.tsv: one row per file (written or not), from each
##   project's comparisons/<lo>/<project>/release_files.tsv
## * release_md5sums.txt: "md5  path" lines for the written files, with paths
##   relative to processed-data/03_sync/01_sync_to_recount3/release, so that
##   "md5sum -c release_md5sums.txt" works from that directory and from the
##   destination after the upload.
##
## The upload itself is done by the recount3 maintainers, for example with
##   cd processed-data/03_sync/01_sync_to_recount3/release
##   aws s3 sync --dryrun . s3://recount-opendata/recount3/release/
##   rsync -av --dry-run ./ <IDIES host>:<recount3 path>/release/

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
SYNCDIR="${MAINDIR}/processed-data/03_sync/01_sync_to_recount3"
OUTDIR="${MAINDIR}/processed-data/03_sync/02_release_manifest"
mkdir -p "${OUTDIR}"

## One header, then the rows of every project
first=1
: > "${OUTDIR}/release_files.tsv"
while IFS= read -r f; do
    if [[ ${first} -eq 1 ]]; then
        cat "${f}" >> "${OUTDIR}/release_files.tsv"
        first=0
    else
        tail -n +2 "${f}" >> "${OUTDIR}/release_files.tsv"
    fi
done < <(find "${SYNCDIR}/comparisons" -name release_files.tsv | sort)

## md5 list of the written files (columns: file, written, md5)
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["written"] == "TRUE" { print $col["md5"] "  " $col["file"] }' \
    "${OUTDIR}/release_files.tsv" > "${OUTDIR}/release_md5sums.txt"
echo "Files to upload: $(wc -l < "${OUTDIR}/release_md5sums.txt")"
echo "Total size: $(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["written"] == "TRUE" { s += $col["bytes"] } END { printf "%.2f GB", s / 1e9 }' "${OUTDIR}/release_files.tsv")"

## Every file in release/ has to be in the list, and match its md5 sum
cd "${SYNCDIR}/release"
n_files=$(find . -type f | wc -l)
n_listed=$(wc -l < "${OUTDIR}/release_md5sums.txt")
if [[ ${n_files} -ne ${n_listed} ]]; then
    echo "release/ has ${n_files} files but ${n_listed} are listed"
    exit 1
fi
md5sum -c --quiet "${OUTDIR}/release_md5sums.txt"
echo "All md5 sums match"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
