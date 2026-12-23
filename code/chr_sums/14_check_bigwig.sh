#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=12G
#SBATCH --job-name=14_check_bigwig
#SBATCH -c 2
#SBATCH -t 0-01:00:00
#SBATCH -o logs/14_check_bigwig.txt
#SBATCH -e logs/14_check_bigwig.txt

## SRR3647494 (SRP076277) is the only human sample whose published gene sums are
## not those of its per-run file: 118 genes of chr21, chr22 and chrX are 0 or too
## small. Is its BigWig file complete? Sums it over the disjoint exons of the per-run
## file with megadepth and compares them.
##
## Usage: sbatch 14_check_bigwig.sh

set -e -o pipefail
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/chr_sums/14_check_bigwig"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
d="/dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_7/77/SRP076277/94/SRR3647494/sra_human_v3_71_in8111_att0"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "${OUTDIR}/tmp.XXXXXX")
zstd -dcq "${d}/"*.all.exon_bw_count.zst > "${TMP}/per_run.tsv"
cut -f 1-3 "${TMP}/per_run.tsv" > "${TMP}/exons.bed"
bw=$(ls "${d}/"*'!sra.all.bw')
for i in 1 2; do
    singularity exec -B "${TMP}" -B "${d}" "${SIF}" /recount-unify/rejoin/megadepth120 "${bw}" --annotation "${TMP}/exons.bed" --sums-only > "${TMP}/bigwig.${i}" 2> "${TMP}/log" < /dev/null
done
tail -n 3 "${TMP}/log"
cmp "${TMP}/bigwig.1" "${TMP}/bigwig.2" && echo "Both runs of megadepth are identical"
wc -l "${TMP}/per_run.tsv" "${TMP}/bigwig.1"
paste "${TMP}/per_run.tsv" "${TMP}/bigwig.1" | awk -F'\t' -v OFS='\t' '
    { n[$1]++; a[$1] += $4; b[$1] += $5; if ($4 != $5) { d[$1]++; x = $4 - $5; if (x < 0) x = -x; if (x > m[$1]) m[$1] = x } }
    END { print "chr", "exons", "differ", "max_diff", "per_run", "bigwig"; for (c in n) if (a[c] || b[c]) print c, n[c], d[c] + 0, m[c] + 0, a[c], b[c] }' | tee "${OUTDIR}/chromosomes.tsv" | grep -P '^chr([0-9]+|[XYMr])\t'
find "${TMP}" -delete
