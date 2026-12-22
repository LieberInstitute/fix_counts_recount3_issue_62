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
## Writes summary.tsv and not_ok.tsv in that folder.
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
## Files that S3 has, but are not BigWig files: are they all zeros?
export OUTDIR
{
    echo -e "organism\tsource\tproject\trun\tbytes\tstatus\tall_zeros"
    awk -F'\t' '$6 != "ok"' "${OUTDIR}"/status.*.tsv | sort | cut -f1-7 |
        while IFS=$'\t' read -r organism source project run bytes status file; do
            zeros="not downloaded"
            if [[ -f "${file}.bad" ]]; then
                zeros="no"
                cmp -s -n "$(stat -c %s "${file}.bad")" "${file}.bad" /dev/zero && zeros="yes"
            fi
            echo -e "${organism}\t${source}\t${project}\t${run}\t${bytes}\t${status}\t${zeros}"
        done
} > "${OUTDIR}/not_ok.tsv"
echo "Not ok, by project:"
awk -F'\t' 'NR > 1 { n[$1 " " $3 " " $6 ", all zeros: " $7]++ } END { for (k in n) print n[k], k | "sort -k3" }' "${OUTDIR}/not_ok.tsv"
echo "Of these, samples whose file at JHPCE is not a BigWig file either:"
zcat "${MAINDIR}/processed-data/gencode_latest/02_bigwig_summary/samples.tsv.gz" |
    awk -F'\t' 'NR == FNR { if (FNR > 1) bad[$3 FS $4] = 1; next } ($3 FS $4) in bad { n[$NF]++ } END { for (k in n) print n[k], k }' "${OUTDIR}/not_ok.tsv" -
echo "Partial files: $(find "${OUTDIR}/bigwigs" -name "*.part" -o -name "*.bad" | wc -l)"

echo "**** Job ends ****"
date
