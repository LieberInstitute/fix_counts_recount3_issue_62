#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=06_make_beds
#SBATCH -c 20
#SBATCH -t 0-04:00:00
#SBATCH -o logs/06_make_beds.txt
#SBATCH -e logs/06_make_beds.txt

## gencode_latest_counts_plan.md, step 1.3: makes the exon and exon segment
## BED file of each GENCODE annotation with step 1 of the monorail-external
## reannotation workflow (exons_from_GTF2monorail_input_BED_file.py, unchanged,
## and the 2 sorts of reannotate.sh).
##
## The script compares every pair of exon rows of a gene, and GTF files repeat
## an exon for each of its transcripts. To make it fast, it gets each exon
## (chromosome, coordinates, strand, gene_id and exon_id) only once, and runs on
## each chromosome in parallel (it only compares exons of the same chromosome
## and gene). Exons repeated in the GTF file get the "full_exon" label instead
## of an extra segment row with the same coordinates, so the sums do not change:
## the last part checks this on chr21 of v26 and chr19 of M23.
##
## Writes, in processed-data/gencode_latest/06_make_beds: <annotation>.bed, and
## <annotation>.exons.gtf (the unique exon rows).
##
## Usage: sbatch 06_make_beds.sh

set -e -o pipefail
export LC_ALL=C

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
INDIR="${MAINDIR}/processed-data/gencode_latest/05_get_annotations"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/06_make_beds"
export SCRIPT="${INDIR}/reannotation/exons_from_GTF2monorail_input_BED_file.py"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d)
export TMP
trap 'find "${TMP}" -delete' EXIT
python3 --version

## exon rows of a GTF file, once per chromosome, coordinates, strand and ids
unique_exons() {
    zcat "$1" | awk -F'\t' '
        /^#/ || $3 != "exon" { next }
        {
            g = $9; sub(/.*gene_id "/, "", g); sub(/".*/, "", g)
            e = $9; sub(/.*exon_id "/, "", e); sub(/".*/, "", e)
            k = $1 FS $4 FS $5 FS $7 FS g FS e
            if (!(k in seen)) { seen[k] = 1; print }
        }'
}
run_one() { python3 "${SCRIPT}" "$1" "${1%.gtf}.bed" > "${1%.gtf}.log"; }
export -f run_one

ANNOTATIONS="gencode.v26.chr_patch_hapl_scaff gencode.v50.chr_patch_hapl_scaff gencode.v50.primary_assembly gencode.vM23.primary_assembly gencode.vM25.primary_assembly"
for a in ${ANNOTATIONS}; do
    (
        mkdir -p "${TMP}/${a}"
        unique_exons "${INDIR}/gencode/${a}.annotation.gtf.gz" > "${OUTDIR}/${a}.exons.gtf"
        awk -F'\t' -v d="${TMP}/${a}" '{ f = d "/" $1 ".gtf"; if (f != last) { if (last) close(last); last = f } print >> f }' "${OUTDIR}/${a}.exons.gtf"
    ) &
done
wait
date
## largest chromosomes first
find "${TMP}" -name "*.gtf" -size +0 -printf '%s\t%p\n' | sort -k1,1nr | cut -f2 |
    xargs -P "${SLURM_CPUS_PER_TASK:-4}" -I{} bash -c 'run_one {}'
date
for a in ${ANNOTATIONS}; do
    find "${TMP}/${a}" -name "*.bed" -print0 | xargs -0 cat | sort -u | sort -t$'\t' -k1,1 -k2,2n -k3,3n > "${OUTDIR}/${a}.bed"
    [[ $(find "${TMP}/${a}" -name "*.gtf" | wc -l) == $(find "${TMP}/${a}" -name "*.bed" | wc -l) ]] || { echo "BED files missing"; exit 1; }
    echo "${a}: $(wc -l < "${OUTDIR}/${a}.exons.gtf") unique exons, $(wc -l < "${OUTDIR}/${a}.bed") BED rows, $(cut -f1-3 "${OUTDIR}/${a}.bed" | sort -u | wc -l) unique intervals"
done

echo "Check: the script on all the exon rows of 1 chromosome gives the same gene segments and exons"
check() {
    local a=$1 chr=$2 t="${TMP}/check_$2"
    zcat "${INDIR}/gencode/${a}.annotation.gtf.gz" | awk -F'\t' -v c="${chr}" '$1 == c && $3 == "exon"' > "${t}.gtf"
    run_one "${t}.gtf"
    awk -F'\t' -v c="${chr}" '$1 == c' "${OUTDIR}/${a}.bed" > "${t}.dedup.bed"
    for f in "${t}.bed" "${t}.dedup.bed"; do
        awk -F'\t' '{ split($4, n, "|"); if (n[3] != "") print $1, $2, $3, $6, n[1] }' "${f}" | sort -u > "${f}.genes"
        awk -F'\t' '{ split($4, n, "|"); if (n[3] != "exon_segment") print $1, $2, $3, $6, n[1], n[2] }' "${f}" | sort -u > "${f}.exons"
    done
    cmp "${t}.bed.genes" "${t}.dedup.bed.genes" && cmp "${t}.bed.exons" "${t}.dedup.bed.exons" &&
        echo "${a} ${chr}: same ($(sort -u "${t}.bed" | wc -l) rows with all the exon rows, $(wc -l < "${t}.dedup.bed") with unique exons)"
}
check gencode.v26.chr_patch_hapl_scaff chr21 &
p1=$!
check gencode.vM23.primary_assembly chr19 &
p2=$!
wait "${p1}"
wait "${p2}"

echo "**** Job ends ****"
date
