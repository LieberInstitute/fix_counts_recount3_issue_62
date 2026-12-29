#!/bin/bash
## Sizes of the BigWig files that are only compressed (.zst) at JHPCE, from their zstd
## headers, for 12_bigwig_sizes.py.
## Usage: srun -p katun -c 16 --mem=4G bash 12_zst_sizes.sh
## Writes processed-data/final_checks/12_bigwig_sizes/zst_sizes.tsv.gz: folder and bytes
set -e -o pipefail
P="$(git rev-parse --show-toplevel)/processed-data"
one() {
    for d in "$@"; do
        f=$(find "${d}" -maxdepth 1 -name '*.all.bw.zst')
        n=$(zstd -lv "${f}" 2> /dev/null | awk -F'[()]' '/^Decompressed Size/ { split($2, a, " "); print a[1] }')
        echo -e "${d}\t${n}"
    done
}
export -f one
zcat "${P}/gencode_latest/02_bigwig_summary/samples.tsv.gz" | awk -F'\t' '$6 == "zst" { print $5 }' |
    xargs -P 32 -d '\n' -n 50 bash -c 'one "$@"' _ | gzip > "${P}/final_checks/12_bigwig_sizes/zst_sizes.tsv.gz"
zcat "${P}/final_checks/12_bigwig_sizes/zst_sizes.tsv.gz" | awk -F'\t' '{ n[$2 != ""]++ } END { print "with size: " n[1] + 0 ", without: " n[0] + 0 }'
