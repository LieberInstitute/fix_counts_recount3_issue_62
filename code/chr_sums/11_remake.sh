#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=12G
#SBATCH --job-name=11_remake
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH -o logs/11_remake.%x.%a.txt
#SBATCH -e logs/11_remake.%x.%a.txt

## Makes the published files with errors again from the per-run files of their
## samples (remake.c), for the projects of 11_list_projects.sh: the exon files of
## the 6 annotations of human tranches 4 and 9, and the gene and exon files of
## mouse tranche 8.
##
## Writes, in processed-data/chr_sums/11_remake:
## * release/<organism>/data_sources/sra/<type>_sums/<lo>/<project>/ (not in git):
##   the new files, with the layout of recount3
## * changes/<organism>.<project>.tsv (not in git): the changes from the published
##   files, by annotation, sample and chromosome
## Projects with a changes file are not made again.
##
## Usage: sbatch -J small --array=1-100%50 11_remake.sh 1 500
##        sbatch -J large --array=1-10 --mem=40G 11_remake.sh 501 100000
## (projects with that number of samples), or, for some projects,
## sbatch -J test --array=1 11_remake.sh 1 500 SRP026454 SRP101669

set -e -o pipefail
export LC_ALL=C
echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"
min=$1
max=$2
shift 2
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/chr_sums"
OUT="${D}/11_remake"
mkdir -p "${OUT}/changes" "${OUT}/tmp"
TMP=$(mktemp -d "${OUT}/tmp/${SLURM_JOB_NAME}.${SLURM_ARRAY_TASK_ID}.XXXXXX")
gcc -O2 -fopenmp -o "${TMP}/remake" remake.c

awk -F'\t' -v min="${min}" -v max="${max}" -v p="$*" -v t="${SLURM_ARRAY_TASK_ID}" -v n="${SLURM_ARRAY_TASK_MAX}" '
    BEGIN { k = split(p, a, " "); for (i = 1; i <= k; i++) keep[a[i]] = 1 }
    $4 >= min && $4 <= max && (!k || ($2 in keep)) && ++i % n == t % n' "${OUT}/projects.tsv" > "${TMP}/projects.tsv"
echo "$(wc -l < "${TMP}/projects.tsv") projects"
while IFS=$'\t' read -r organism project set samples published; do
    [[ -e "${OUT}/changes/${organism}.${project}.tsv" ]] && continue
    echo "$(date) ${organism} ${project} ${set}: ${samples} samples"
    awk -F'\t' -v OFS='\t' -v o="${organism}" -v p="${project}" '$1 == o && $2 == p { print $3, $4 }' "${OUT}/samples.tsv" > "${TMP}/samples.tsv"
    : > "${TMP}/files.tsv"
    for f in "${published}"/sra.*_sums."${project}".*.gz; do
        name="${f##*/}"
        type="${name#sra.}"
        type="${type%%_sums*}"
        a="${name%.gz}"
        a="${a##*.}"
        printf '%s\t%s\t%s\t%s\n' "${type}.${a}" "${D}/10_row_maps/${organism}.${type}.${a}.tsv" "${f}" "${TMP}/${name}" >> "${TMP}/files.tsv"
    done
    n_files=$(wc -l < "${TMP}/files.tsv")
    [[ ("${organism}" == human && "${n_files}" == 6) || ("${organism}" == mouse && "${n_files}" == 2) ]] || { echo "FAILED: ${n_files} published files"; continue; }
    if ! "${TMP}/remake" "${D}/10_row_maps/${organism}.pieces.tsv" "${TMP}/samples.tsv" "${TMP}/files.tsv" "${TMP}/changes.tsv" "${SLURM_CPUS_PER_TASK}" < /dev/null; then
        echo "FAILED: ${project}"
        continue
    fi
    while IFS=$'\t' read -r id _ _ new; do
        dir="${OUT}/release/${organism}/data_sources/sra/${id%%.*}_sums/${project: -2}/${project}"
        mkdir -p "${dir}"
        gzip -t "${new}"
        mv "${new}" "${dir}/"
    done < "${TMP}/files.tsv"
    mv "${TMP}/changes.tsv" "${OUT}/changes/${organism}.${project}.tsv"
done < "${TMP}/projects.tsv"
find "${TMP}" -delete
echo "**** Job ends ****"
date
