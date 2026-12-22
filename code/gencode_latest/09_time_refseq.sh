#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=24G
#SBATCH --job-name=09_time_refseq
#SBATCH -c 6
#SBATCH -t 0-01:00:00
#SBATCH -o logs/09_time_refseq.txt
#SBATCH -e logs/09_time_refseq.txt

## gencode_latest_counts_plan.md, step 2.2: how much longer would megadepth
## take with RefSeq in addition to GENCODE v50? Uses the RefSeq 109 exons of the
## unifier references as a stand-in for a newer RefSeq release, and the disjoint
## exons of v50, of RefSeq 109, and of both (see 08_disjoint_exons.py).
##
## Usage: sbatch 09_time_refseq.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
BED="${MAINDIR}/processed-data/gencode_latest/06_make_beds/gencode.v50.primary_assembly.bed"
UNIFY="${MAINDIR}/processed-data/human/07_realign/00_get_unify_refs/hg38_unify/disjoint2exons.bed"
SAMPLES="${MAINDIR}/processed-data/gencode_latest/02_bigwig_summary/samples.tsv.gz"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/09_time_refseq"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d)
trap 'find "${TMP}" -delete' EXIT
module load singularity/3.11.4

grep -v "exon_segment" "${BED}" | cut -f1-4 > "${TMP}/v50.exons"
awk -F'\t' -v OFS='\t' '$10 ~ /\.R109$/ { print $7, $8, $9, "R109" }' "${UNIFY}" | sort -u > "${TMP}/R109.exons"
cat "${TMP}/v50.exons" "${TMP}/R109.exons" > "${TMP}/v50_R109.exons"
for b in v50 R109 v50_R109; do
    echo -n "${b}: "
    python3 08_disjoint_exons.py disjoin "${TMP}/${b}.exons" "${TMP}/${b}.bed"
done

time_sample() {
    local run=$1 dir bw b i t0 t1
    dir=$(awk -F'\t' -v r="${run}" '$4 == r { print $5 }' "${TMP}/samples.tsv")
    bw=$(find "${dir}/" -maxdepth 1 -name "*.all.bw")
    cp "${bw}" "${TMP}/${run}.bw"
    for i in 1 2; do
        for b in v50 v50_R109; do
            t0=$(date +%s.%N)
            singularity exec -B "${TMP}" "${SIF}" /recount-unify/rejoin/megadepth120 "${TMP}/${run}.bw" \
                --annotation "${TMP}/${b}.bed" --sums-only < /dev/null > "${TMP}/${run}.${b}.sums" 2> "${TMP}/${run}.${b}.log"
            t1=$(date +%s.%N)
            echo -e "${run}\t${b}\t$(wc -l < "${TMP}/${b}.bed")\t${i}\t$(awk -v a="${t0}" -v b="${t1}" 'BEGIN { printf "%.1f", b - a }')"
        done
    done > "${TMP}/${run}.timing"
}
zcat "${SAMPLES}" > "${TMP}/samples.tsv"
pids=()
RUNS="SRR8606024 SRR2048469 SRR8429975"
for run in ${RUNS}; do time_sample "${run}" & pids+=($!); done
for p in "${pids[@]}"; do wait "${p}"; done
{
    echo -e "run\tbed\tbed_rows\trepeat\tseconds"
    for run in ${RUNS}; do cat "${TMP}/${run}.timing"; done
} | tee "${OUTDIR}/timing.tsv"

echo "**** Job ends ****"
date
