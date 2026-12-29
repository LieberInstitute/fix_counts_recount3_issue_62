#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=8G
#SBATCH --job-name=upload_to_s3
#SBATCH -c 4
#SBATCH -t 7-00:00:00
#SBATCH -o upload_to_s3.%x.%j.txt
#SBATCH -e upload_to_s3.%x.%j.txt

## Uploads release/files to recount3's S3 bucket. It only adds and replaces files: it
## never deletes any. It needs the AWS command line (aws) with permission to write to the
## bucket; AWS_PROFILE picks the profile, if it is not the default one.
##
## In this folder (release), in this order:
##
##   sbatch -J check     upload_to_s3.sh check      # the files are those of the manifest
##   sbatch -J dryrun    upload_to_s3.sh dryrun     # what would be uploaded, to dryrun.*.txt
##   sbatch -J corrected upload_to_s3.sh corrected  # replaces the files with errors
##   sbatch -J new       upload_to_s3.sh new        # adds the new annotations
##   sbatch -J verify    upload_to_s3.sh verify     # compares S3 with the manifest
##
## * "corrected" comes first, and has to finish: its counts, junctions, recount_qc and
##   lists of samples go together. "new" adds files that no version of recount3 uses yet.
## * If a step stops, submit it again: it only uploads what is missing.
## * EXTRA has more options for aws s3 sync. For example, most of the large public files are
##   in the storage class INTELLIGENT_TIERING, and the small ones in STANDARD:
##   EXTRA="--storage-class INTELLIGENT_TIERING" uses that class for all of them.

set -e -o pipefail
STEP=$1
DEST=${DEST:-s3://recount-opendata/recount3/release}
EXTRA=${EXTRA:-}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
command -v aws > /dev/null || module load aws/2.28
[[ -d files && -s manifest.tsv.gz ]] || { echo "Run it in the release folder"; exit 1; }

## The files of the new annotations. All the others replace a public file
NEW=("*.G050.gz" "*.R202611.gz" "*.M025.gz" "*.G050.gtf.gz" "*.R202611.gtf.gz" "*.M025.gtf.gz")
skip_new=(); only_new=(--exclude "*")
for x in "${NEW[@]}"; do
    skip_new+=(--exclude "${x}")
    only_new+=(--include "${x}")
done

check() {
    ## Same files and sizes as in the manifest, so nothing else is uploaded
    diff <(zcat manifest.tsv.gz | tail -n +2 | awk -F'\t' '{ print $1 "\t" $7 }' | LC_ALL=C sort) \
        <(find files -type f -printf '%P\t%s\n' | LC_ALL=C sort) > check.diff.txt ||
        { echo "The files are not those of the manifest: see check.diff.txt"; exit 1; }
    [[ $(find files -type l | wc -l) == 0 ]] || { echo "There are symbolic links"; exit 1; }
    zcat manifest.tsv.gz | awk -F'\t' 'NR > 1 { n[$2]++; b[$2] += $7 } END { for (i in n) printf "%s: %d files, %.1f GB\n", i, n[i], b[i] / 1e9 }'
}

date
case "${STEP}" in
    check)
        check
        ;;
    dryrun)
        check
        # shellcheck disable=SC2086
        aws s3 sync --dryrun ${EXTRA} "${skip_new[@]}" files "${DEST}" > dryrun.corrected.txt
        # shellcheck disable=SC2086
        aws s3 sync --dryrun ${EXTRA} "${only_new[@]}" files "${DEST}" > dryrun.new.txt
        zcat manifest.tsv.gz | awk -F'\t' 'NR > 1 { n[$2]++ } END { print "In the manifest: " n["replace"] " corrected and " n["add"] " new files" }'
        echo "Would be uploaded: $(wc -l < dryrun.corrected.txt) corrected and $(wc -l < dryrun.new.txt) new files"
        echo "The numbers have to be the same, before uploading anything."
        ;;
    corrected)
        check
        # shellcheck disable=SC2086
        aws s3 sync --only-show-errors ${EXTRA} "${skip_new[@]}" files "${DEST}"
        ;;
    new)
        check
        # shellcheck disable=SC2086
        aws s3 sync --only-show-errors ${EXTRA} "${only_new[@]}" files "${DEST}"
        ;;
    verify)
        python3 verify_upload.py s3
        ;;
    *)
        echo "Usage: upload_to_s3.sh check, dryrun, corrected, new or verify"
        exit 1
        ;;
esac
echo "Done: ${STEP}"
date
