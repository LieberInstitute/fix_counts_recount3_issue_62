#!/bin/bash
#SBATCH -p transfer
#SBATCH --mem=8G
#SBATCH --job-name=13_download_bigwigs
#SBATCH -c 8
#SBATCH -t 1-00:00:00
#SBATCH -o logs/13_download_bigwigs.txt
#SBATCH -e logs/13_download_bigwigs.txt

## Downloads, approved on 2026-12-29:
## * the 263 BigWig files of the LIBD project DGGCL (110.2 GB). The project is not in the
##   list of projects of LIBD, so 04_list_missing_urls.sh didn't find it. They go
##   with the other downloaded ones, in 10_download_bigwigs/bigwigs
## * the 7 public BigWig files whose size is not the one of their copy at JHPCE
##   (12_bigwig_sizes.py; 0.86 GB), to processed-data/final_checks/13_download_bigwigs
##
## Each file is checked with its size and S3 checksum. It can be submitted again.
## Usage: sbatch 13_download_bigwigs.sh

set -e -o pipefail
date
MAINDIR=$(git rev-parse --show-toplevel)
P="${MAINDIR}/processed-data"
export ETAG="${MAINDIR}/code/gencode_latest/s3_etag.py"
OUT="${P}/final_checks/13_download_bigwigs"
BW="${P}/gencode_latest/10_download_bigwigs/bigwigs/human/LIBD/DGGCL"
mkdir -p "${OUT}" "${BW}"
get() { # path, bytes, etag, folder
    local f="$4/$(basename "$1")" i
    [[ -e "${f}" && $(stat -c %s "${f}") == "$2" ]] && return 0
    for i in 1 2 3 4; do
        if curl -sSf --retry 3 -o "${f}.part" "https://recount-opendata.s3.amazonaws.com/recount3/release/$1" &&
            [[ $(stat -c %s "${f}.part") == "$2" ]] && python3 "${ETAG}" "${f}.part" "$3"; then
            mv "${f}.part" "${f}"
            return 0
        fi
        sleep $((i * 10))
    done
    echo "FAILED: $1"
}
export -f get
{
    zcat "${P}/final_checks/03_list_public/public.tsv.gz" | awk -F'\t' -v d="${BW}" '$1 ~ "^human/data_sources/LIBD/base_sums/CL/DGGCL/.*[.]ALL[.]bw$" { print $1; print $2; print $3; print d }'
    zcat "${P}/final_checks/03_list_public/public.tsv.gz" | awk -F'\t' -v d="${OUT}" 'NR == FNR { if (FNR > 1) p[$6] = 1; next } $1 in p { print $1; print $2; print $3; print d }' "${P}/final_checks/12_bigwig_sizes/different.tsv" -
} | xargs -d '\n' -n 4 -P 8 bash -c 'get "$@"' _
echo "DGGCL: $(find "${BW}" -name '*.bw' | wc -l) of 263 files; others: $(find "${OUT}" -name '*.bw' | wc -l) of 7"
date
