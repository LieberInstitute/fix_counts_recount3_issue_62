#!/bin/bash

## Downloads the published gene files of SRP076277 (6 annotations, 16 MB), whose
## counts of SRR3647494 are wrong (14_check_bigwig.sh), to
## processed-data/chr_sums/15_fix_genes/published (not in git), and checks their
## S3 checksums (code/gencode_latest/s3_etag.py).
##
## Usage: bash 15_download_genes.sh

set -e -o pipefail
MAINDIR=$(git rev-parse --show-toplevel)
OUT="${MAINDIR}/processed-data/chr_sums/15_fix_genes/published"
URL=https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/gene_sums/77/SRP076277
mkdir -p "${OUT}"
for a in G026 G029 F006 R109 ERCC SIRV; do
    f="${OUT}/sra.gene_sums.SRP076277.${a}.gz"
    [[ -s "${f}" ]] && continue
    curl -sSf --retry 5 -D "${f}.headers" -o "${f}.part" "${URL}/${f##*/}"
    etag=$(tr -d '\r"' < "${f}.headers" | awk 'tolower($1) == "etag:" { print $2 }')
    python3 "${MAINDIR}/code/gencode_latest/s3_etag.py" "${f}.part" "${etag}"
    mv "${f}.part" "${f}"
    find "${f}.headers" -delete
    echo "${f##*/}: $(stat -c %s "${f}") bytes"
done
