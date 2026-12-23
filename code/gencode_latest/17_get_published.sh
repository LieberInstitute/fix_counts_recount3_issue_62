#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=17_get_published
#SBATCH -c 2
#SBATCH -t 0-04:00:00
#SBATCH -o logs/17_get_published.txt
#SBATCH -e logs/17_get_published.txt

## gencode_latest_counts_plan.md, step 2.1: downloads the published G026 or M023
## gene and exon counts of the pilot projects (92 files, 2.8 GB), and checks
## their S3 checksums (s3_etag.py).
##
## Usage: sbatch 17_get_published.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
export OUTDIR="${D}/17_compare_published/published"
export S3="https://recount-opendata.s3.amazonaws.com/recount3/release"
mkdir -p "${OUTDIR}/human" "${OUTDIR}/mouse"

get_file() {
    local organism=$1 source=$2 project=$3 type=$4 id="G026" name file i etag
    [[ "${organism}" == "mouse" ]] && id="M023"
    name="${source}.${type}_sums.${project}.${id}.gz"
    file="${OUTDIR}/${organism}/${name}"
    [[ -s "${file}" ]] && return 0
    for i in 1 2 3; do
        if curl -sSf --retry 5 -D "${file}.headers" -o "${file}.part" \
            "${S3}/${organism}/data_sources/${source}/${type}_sums/${project: -2}/${project}/${name}" < /dev/null; then
            etag=$(tr -d '\r"' < "${file}.headers" | awk 'tolower($1) == "etag:" { print $2 }')
            if python3 s3_etag.py "${file}.part" "${etag}"; then
                mv "${file}.part" "${file}"
                find "${file}.headers" -delete
                return 0
            fi
        fi
    done
    echo "Failed: ${name}"
    return 1
}
export -f get_file
awk -F'\t' 'NR > 1 { for (i = 1; i <= 2; i++) { print $1; print $2; print $3; print (i == 1 ? "gene" : "exon") } }' "${D}/15_list_samples/pilot.tsv" |
    xargs -n 4 -P 8 bash -c 'get_file "$@"' _
find "${OUTDIR}" -name "*.gz" -printf '%s\n' | awk '{ n++; b += $1 } END { print n, "files,", b / 1e9, "GB" }'

echo "**** Job ends ****"
date
