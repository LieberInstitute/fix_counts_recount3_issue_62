#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=30G
#SBATCH --job-name=17_remake_genes
#SBATCH -c 4
#SBATCH -t 0-01:00:00
#SBATCH -o logs/17_remake_genes.txt
#SBATCH -e logs/17_remake_genes.txt

## Makes the gene files of SRP076277 again from the per-run files of its samples
## (remake.c), since those of SRR3647494 are wrong (14_check_bigwig.sh). The other
## 27 samples should not change.
##
## Writes the files with the ones of 11_remake.sh, in
## processed-data/chr_sums/11_remake/release (not in git), and the changes from the
## published files in processed-data/chr_sums/15_fix_genes/changes.tsv
##
## Usage: sbatch 17_remake_genes.sh (after 15_download_genes.sh)

set -e -o pipefail
export LC_ALL=C
module load conda_R/4.6
P=SRP076277
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/chr_sums"
OUT="${D}/15_fix_genes"
Rscript 16_gene_maps.R
TMP=$(mktemp -d "${OUT}/tmp.XXXXXX")
gcc -O2 -fopenmp -o "${TMP}/remake" remake.c
zcat "${MAINDIR}/processed-data/gencode_latest/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' -v OFS='\t' -v p="${P}" '$1 == "human" && $2 == "sra" && $3 == p { print $7, $5 }' > "${TMP}/samples.tsv"
echo "$(wc -l < "${TMP}/samples.tsv") samples"
for a in G026 G029 F006 R109 ERCC SIRV; do
    name="sra.gene_sums.${P}.${a}.gz"
    printf '%s\t%s\t%s\t%s\n' "gene.${a}" "${D}/10_row_maps/human.gene.${a}.tsv" "${OUT}/published/${name}" "${TMP}/${name}"
done > "${TMP}/files.tsv"
"${TMP}/remake" "${D}/10_row_maps/human.pieces.tsv" "${TMP}/samples.tsv" "${TMP}/files.tsv" "${TMP}/changes.tsv" "${SLURM_CPUS_PER_TASK}"
dir="${D}/11_remake/release/human/data_sources/sra/gene_sums/${P: -2}/${P}"
mkdir -p "${dir}"
for f in "${TMP}"/*.gz; do gzip -t "${f}"; mv "${f}" "${dir}/"; done
mv "${TMP}/changes.tsv" "${OUT}/changes.tsv"
find "${TMP}" -delete
cat "${OUT}/changes.tsv"
ls -l "${dir}"
