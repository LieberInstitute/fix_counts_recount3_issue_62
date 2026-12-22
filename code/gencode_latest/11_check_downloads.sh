#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=11_check_downloads
#SBATCH -c 1
#SBATCH -t 0-02:00:00
#SBATCH -o logs/11_check_downloads.txt
#SBATCH -e logs/11_check_downloads.txt

## gencode_latest_counts_plan.md, step 1.2: sums up 10_download_bigwigs.sh. Every
## file on S3 must be there, with its size.
##
## Usage: sbatch 11_check_downloads.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
URLS="${MAINDIR}/processed-data/gencode_latest/04_list_missing_urls/urls.tsv.gz"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/10_download_bigwigs"

find "${OUTDIR}/bigwigs" -name "*.ALL.bw" -printf '%f\t%s\n' > "${OUTDIR}/found.tmp"
zcat "${URLS}" | awk -F'\t' -v OFS='\t' '
    BEGIN { print "organism", "source", "status", "samples", "gb" }
    NR == FNR { size[$1] = $2; next }
    $5 != 200 { next }
    {
        f = $7; sub(/.*\//, "", f)
        s = !(f in size) ? "missing" : (size[f] == $6 ? "ok" : "wrong size")
        n[$1 OFS $2 OFS s]++; gb[$1 OFS $2 OFS s] += $6 / 1e9
    }
    END { for (k in n) printf "%s\t%d\t%.1f\n", k, n[k], gb[k] | "sort" }' "${OUTDIR}/found.tmp" - |
    tee "${OUTDIR}/summary.tsv"
find "${OUTDIR}/found.tmp" -delete
echo "Not ok:"
awk -F'\t' '$6 != "ok"' "${OUTDIR}"/status.*.tsv | head -50
echo "Partial files: $(find "${OUTDIR}/bigwigs" -name "*.part" -o -name "*.bad" | wc -l)"

echo "**** Job ends ****"
date
