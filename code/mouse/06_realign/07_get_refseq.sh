#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=2G
#SBATCH --job-name=07_get_refseq
#SBATCH -c 1
#SBATCH -t 0-02:00:00
#SBATCH -o logs/07_get_refseq.txt
#SBATCH -e logs/07_get_refseq.txt
#SBATCH --mail-type=ALL

## Download the reference sequences that the .sra file of SRR6237211
## (SRP095033) depends on. Its .sra file stores the reads as alignments
## against GRCm38 (an SRA alignment database made from a BAM file), so
## fastq-dump needs these sequences to write the reads. fastq-dump 2.9.1 (in
## the recount-rs5 1.0.2 image) would download them from NCBI, but it fails
## NCBI's TLS verification, so we download them with curl, and
## 04_realign_runs.sh puts them in fastq-dump's working directory, where it
## finds them.
##
## references.tsv lists the references of SRR6237211 (SEQ_ID and NAME of its
## REFERENCE table, from
## vdb-dump SRR6237211.sra -T REFERENCE -C SEQ_ID,NAME -f tab | uniq). The 22
## RefSeq sequences (NC_*) are on NCBI's site; the 42 unplaced contigs
## (GL* and JH*) are not, and are stored in the .sra file itself.

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/07_get_refseq"
mkdir -p "${OUTDIR}/refseq"
cd "${OUTDIR}/refseq"

echo -e "accession\tdownloaded\tbytes\tmd5" > "${OUTDIR}/downloads.tsv"
for a in $(cut -f 1 "${OUTDIR}/references.tsv"); do
    if curl -sSf --retry 5 -o "${a}.tmp" "https://ftp.ncbi.nlm.nih.gov/sra/refseq/${a}" 2> /dev/null; then
        mv "${a}.tmp" "${a}"
        echo -e "${a}\tyes\t$(stat -c %s "${a}")\t$(md5sum < "${a}" | cut -d ' ' -f 1)" >> "${OUTDIR}/downloads.tsv"
    else
        rm -f "${a}.tmp"
        echo -e "${a}\tno\t\t" >> "${OUTDIR}/downloads.tsv"
    fi
done
echo "Downloaded: $(grep -c "	yes	" "${OUTDIR}/downloads.tsv") of $(($(wc -l < "${OUTDIR}/downloads.tsv") - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
