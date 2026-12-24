#!/bin/bash

## Checks if the public BigWig files (on S3) of the runs of 24_list_damaged.sh are
## damaged too, by comparing their S3 checksums with the original files in the backups
## and with the realigned ones (s3_etag.py). Only reads the headers of the public files.
##
## Writes processed-data/gencode_latest/28_public_damaged/public.tsv: organism, project,
## run, path of the public file in the release, public bytes, bytes of the damaged file,
## bytes of the realigned one, and which of the two the public file is
##
## Usage: bash 28_public_damaged.sh

set -e -o pipefail
MAINDIR=$(git rev-parse --show-toplevel)
export D="${MAINDIR}/processed-data/gencode_latest"
export ETAG="${MAINDIR}/code/gencode_latest/s3_etag.py"
mkdir -p "${D}/28_public_damaged"
one() {
    local o=$1 p=$2 r=$3 old=$4 g=hg38 path h etag bytes a b same=neither
    [[ "${o}" == mouse ]] && g=grcm38
    path="release/${o}/data_sources/sra/base_sums/${p: -2}/${p}/${r: -2}/sra.base_sums.${p}_${r}.ALL.bw"
    h=$(curl -sfI --retry 5 "https://recount-opendata.s3.amazonaws.com/recount3/${path}" < /dev/null | tr -d '\r"')
    etag=$(awk 'tolower($1) == "etag:" { print $2 }' <<< "${h}")
    bytes=$(awk 'tolower($1) == "content-length:" { print $2 }' <<< "${h}")
    a="${old}/${r}!${p}!${g}!sra.all.bw"
    b="${D}/26_realign/${o}/${p}/${r}/realigned_att0/${r}!${p}!${g}!sra.all.bw"
    python3 "${ETAG}" "${a}" "${etag}" 2> /dev/null && same=damaged
    python3 "${ETAG}" "${b}" "${etag}" 2> /dev/null && same=realigned
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${o}" "${p}" "${r}" "${path}" "${bytes}" "$(stat -c %s "${a}")" "$(stat -c %s "${b}")" "${same}"
}
export -f one
{
    echo -e "organism\tproject\trun\tpublic_file\tpublic_bytes\tdamaged_bytes\trealigned_bytes\tpublic_is"
    tr '\t' '\n' < "${D}/24_list_damaged/runs.tsv" | xargs -d '\n' -n 5 -P 4 bash -c 'one "$@"' _ | sort
} > "${D}/28_public_damaged/public.tsv"
cut -f1,8 "${D}/28_public_damaged/public.tsv" | sort | uniq -c
