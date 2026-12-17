#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=2G
#SBATCH --job-name=00_published_sizes
#SBATCH -c 8
#SBATCH -t 0-02:00:00
#SBATCH -o logs/00_published_sizes.txt
#SBATCH -e logs/00_published_sizes.txt
#SBATCH --mail-type=ALL

## Size of the published G026 gene and exon sums file of every recount3 human
## project, from HTTP HEAD requests to the AWS mirror (nothing is
## downloaded), to know how much step 1.3 (chrM counts of every sample)
## would stream.
##
## Results: processed-data/human/04_chrM/00_published_sizes/sizes.tsv
## (project, file_source, type, http_code, bytes)
##
## Usage: sbatch 00_published_sizes.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
PROJECTS="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
OUTDIR="${MAINDIR}/processed-data/human/04_chrM/00_published_sizes"
mkdir -p "${OUTDIR}"

head_size() {
    local project=$1 fs=$2 lo=$3 base=$4 type=$5 url out
    url="${base}/${type}/${lo}/${project}/${fs}.${type}.${project}.G026.gz"
    out=$(curl -sS -I --retry 5 --retry-delay 5 -w 'HTTPCODE %{http_code}\n' "${url}" 2> /dev/null || true)
    echo -e "${project}\t${fs}\t${type}\t$(awk '/^HTTPCODE/ { print $2 }' <<< "${out}")\t$(awk 'tolower($1) == "content-length:" { gsub(/\r/, "", $2); print $2 }' <<< "${out}" | tail -n 1)"
}
export -f head_size

{
    echo -e "project\tfile_source\ttype\thttp_code\tbytes"
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
        { for (t = 1; t <= 2; t++) print $c["project"] "\t" $c["file_source"] "\t" $c["lo"] "\t" $c["base_url"] "\t" (t == 1 ? "gene_sums" : "exon_sums") }' "${PROJECTS}" |
        xargs -P "${SLURM_CPUS_PER_TASK:-1}" -L 1 bash -c 'head_size "$@"' _ | sort
} > "${OUTDIR}/sizes.tsv"

echo "Files by HTTP code:"
tail -n +2 "${OUTDIR}/sizes.tsv" | cut -f 4 | sort | uniq -c
echo "GB by source and type:"
tail -n +2 "${OUTDIR}/sizes.tsv" | awk -F'\t' '{ s[$2 "\t" $3] += $5; n[$2 "\t" $3]++ } END { for (k in s) printf "%s\t%d files\t%.1f GB\n", k, n[k], s[k] / 1e9 }' | sort
echo "Total GB: $(tail -n +2 "${OUTDIR}/sizes.tsv" | awk -F'\t' '{ s += $5 } END { printf "%.1f", s / 1e9 }')"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
