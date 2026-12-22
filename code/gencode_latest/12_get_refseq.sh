#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=12_get_refseq
#SBATCH -c 1
#SBATCH -t 0-02:00:00
#SBATCH -o logs/12_get_refseq.txt
#SBATCH -e logs/12_get_refseq.txt

## gencode_latest_counts_plan.md, step 1.3: downloads the latest RefSeq
## annotation of GRCh38 (GCF_000001405.40-RS_2026_11, November 2026), and the
## assembly report, which has the UCSC names of the RefSeq sequences. Checks
## their md5 sums.
##
## Usage: sbatch 12_get_refseq.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/gencode_latest/05_get_annotations/refseq"
URL="https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/annotation_releases/GCF_000001405.40-RS_2026_11"
mkdir -p "${OUTDIR}"
cd "${OUTDIR}"
FILES="GCF_000001405.40_GRCh38.p14_genomic.gtf.gz GCF_000001405.40_GRCh38.p14_assembly_report.txt"
for f in ${FILES} md5checksums.txt; do
    curl -sSf --retry 5 --connect-timeout 30 -o "${f}" "${URL}/${f}"
done
for f in ${FILES}; do awk -v f="./${f}" '$2 == f' md5checksums.txt; done > md5.wanted
[[ $(wc -l < md5.wanted) == 2 ]] || { echo "md5 sums missing"; exit 1; }
md5sum -c md5.wanted
zcat GCF_000001405.40_GRCh38.p14_genomic.gtf.gz | awk -F'\t' '!/^#/ { n[$3]++ } END { for (k in n) print k, n[k] }' | sort
zcat GCF_000001405.40_GRCh38.p14_genomic.gtf.gz | awk -F'\t' '$3 == "exon"' | sed -n '1,3p' || true

echo "**** Job ends ****"
date
