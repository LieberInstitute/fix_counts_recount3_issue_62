#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=24G
#SBATCH --job-name=08_disjoint_exons
#SBATCH -c 8
#SBATCH -t 0-01:00:00
#SBATCH -o logs/08_disjoint_exons.txt
#SBATCH -e logs/08_disjoint_exons.txt

## gencode_latest_counts_plan.md, step 2.2: would disjoint exons, which the
## unifier uses, make megadepth faster for GENCODE v50 than the BED file of the
## reannotation workflow (which has the full exons and the segments of each
## gene)? Times both on 3 human SRA samples of different sizes, 3 times each,
## and compares the exon and gene sums (see 08_disjoint_exons.py).
##
## Usage: sbatch 08_disjoint_exons.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
BED="${MAINDIR}/processed-data/gencode_latest/06_make_beds/gencode.v50.primary_assembly.bed"
SAMPLES="${MAINDIR}/processed-data/gencode_latest/02_bigwig_summary/samples.tsv.gz"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/08_disjoint_exons"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d)
trap 'find "${TMP}" -delete' EXIT
module load singularity/3.11.4

python3 08_disjoint_exons.py disjoin "${BED}" "${TMP}/disjoint.bed"
cp "${BED}" "${TMP}/workflow.bed"

time_sample() {
    local run=$1 dir bw b i t0 t1
    dir=$(awk -F'\t' -v r="${run}" '$4 == r { print $5 }' "${TMP}/samples.tsv")
    bw=$(find "${dir}/" -maxdepth 1 -name "*.all.bw")
    cp "${bw}" "${TMP}/${run}.bw"
    for i in 1 2 3; do
        for b in workflow disjoint; do
            t0=$(date +%s.%N)
            singularity exec -B "${TMP}" "${SIF}" /recount-unify/rejoin/megadepth120 "${TMP}/${run}.bw" \
                --annotation "${TMP}/${b}.bed" --sums-only < /dev/null > "${TMP}/${run}.${b}.sums" 2> "${TMP}/${run}.${b}.log"
            t1=$(date +%s.%N)
            echo -e "${run}\t$(stat -c %s "${TMP}/${run}.bw")\t${b}\t$(wc -l < "${TMP}/${b}.bed")\t${i}\t$(awk -v a="${t0}" -v b="${t1}" 'BEGIN { printf "%.1f", b - a }')"
        done
    done > "${TMP}/${run}.timing"
    python3 08_disjoint_exons.py compare "${TMP}/workflow.bed" "${TMP}/${run}.workflow.sums" \
        "${TMP}/disjoint.bed" "${TMP}/${run}.disjoint.sums" > "${TMP}/${run}.compare"
}
zcat "${SAMPLES}" > "${TMP}/samples.tsv"
pids=()
RUNS="SRR8606024 SRR2048469 SRR8429975"
for run in ${RUNS}; do time_sample "${run}" & pids+=($!); done
for p in "${pids[@]}"; do wait "${p}"; done

{
    echo -e "run\tfile_bytes\tbed\tbed_rows\trepeat\tseconds"
    for run in ${RUNS}; do cat "${TMP}/${run}.timing"; done
} | tee "${OUTDIR}/timing.tsv"
for run in ${RUNS}; do echo "${run}: $(cat "${TMP}/${run}.compare")"; done | tee "${OUTDIR}/compare.txt"

echo "**** Job ends ****"
date
