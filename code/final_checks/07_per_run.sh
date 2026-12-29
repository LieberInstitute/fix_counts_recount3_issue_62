#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=6G
#SBATCH --job-name=07_per_run
#SBATCH -c 1
#SBATCH -t 0-12:00:00
#SBATCH --array=1-400%180
#SBATCH -o logs/07_per_run.%a.txt
#SBATCH -e logs/07_per_run.%a.txt

## The checksums that the counts of every sample should have, in every annotation, from
## its per-run file at JHPCE (fingerprint.c).
##
## Writes processed-data/final_checks/07_per_run/<organism>.<task>.tsv.gz (not in git):
## project, sample, status, and the checksum and sum of the genes and exons of each
## annotation (gene G026, G029, F006, R109, ERCC, SIRV, and the same for the exons;
## gene M023, ERCC, SIRV and the same for the exons in mouse)
## Usage: sbatch 07_per_run.sh, after 06_weights.sh

set -e -o pipefail
date
echo "Node name: ${HOSTNAME}"
P="$(git rev-parse --show-toplevel)/processed-data"
W="${P}/final_checks/06_weights"
OUT="${P}/final_checks/07_per_run"
mkdir -p "${OUT}"
TMP=$(mktemp -d "${OUT}/tmp.${SLURM_ARRAY_TASK_ID}.XXXXXX")
gcc -O2 -o "${TMP}/fingerprint" fingerprint.c
for organism in mouse human; do
    out="${OUT}/${organism}.${SLURM_ARRAY_TASK_ID}.tsv.gz"
    [[ -e "${out}" ]] && continue
    if [[ ${organism} == human ]]; then annotations="G026 G029 F006 R109 ERCC SIRV"; else annotations="M023 ERCC SIRV"; fi
    files=()
    for t in gene exon; do for a in ${annotations}; do files+=("${W}/${organism}.${t}.${a}.weights"); done; done
    zcat "${P}/gencode_latest/15_list_samples/bigwigs.tsv.gz" |
        awk -F'\t' -v OFS='\t' -v o="${organism}" -v t="${SLURM_ARRAY_TASK_ID}" '$1 == o && $6 != "download" && ++i % 400 == t % 400 { print $3, $7, $5 }' |
        "${TMP}/fingerprint" per_run "${P}/chr_sums/10_row_maps/${organism}.pieces.tsv" "${files[@]}" | gzip > "${TMP}/out"
    mv "${TMP}/out" "${out}"
    zcat "${out}" | cut -f 3 | sort | uniq -c
done
find "${TMP}" -delete
date
