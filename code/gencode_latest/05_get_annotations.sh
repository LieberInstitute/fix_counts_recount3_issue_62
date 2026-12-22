#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=05_get_annotations
#SBATCH -c 4
#SBATCH -t 0-02:00:00
#SBATCH -o logs/05_get_annotations.txt
#SBATCH -e logs/05_get_annotations.txt

## gencode_latest_counts_plan.md, step 1.3: downloads the annotation files:
## * GENCODE v26 and v50 (human), M23 and M25 (mouse) GTF files, checked
##   against GENCODE's MD5SUMS. From the genes of the unifier references, G026
##   was made from the chr_patch_hapl_scaff file of v26, and M023 from the
##   primary_assembly file of M23.
## * the G026 and M023 gene and exon GTF files of recount3
## * the reannotation scripts of monorail-external, at a fixed commit
##
## Files go to processed-data/gencode_latest/05_get_annotations (not in git).
##
## Usage: sbatch 05_get_annotations.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/gencode_latest/05_get_annotations"
mkdir -p "${OUTDIR}/gencode" "${OUTDIR}/recount3" "${OUTDIR}/reannotation"
cd "${OUTDIR}"

GENCODE="https://ftp.ebi.ac.uk/pub/databases/gencode"
RECOUNT3="https://recount-opendata.s3.amazonaws.com/recount3/release"
MONORAIL="https://raw.githubusercontent.com/langmead-lab/monorail-external/318c3d6f3aab92cb0b3325625e563aa034e51706/reannotation"

## path, url
cat > files.tsv <<EOF
gencode/gencode.v26.chr_patch_hapl_scaff.annotation.gtf.gz ${GENCODE}/Gencode_human/release_26
gencode/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz ${GENCODE}/Gencode_human/release_50
gencode/gencode.v50.primary_assembly.annotation.gtf.gz ${GENCODE}/Gencode_human/release_50
gencode/gencode.vM23.primary_assembly.annotation.gtf.gz ${GENCODE}/Gencode_mouse/release_M23
gencode/gencode.vM25.primary_assembly.annotation.gtf.gz ${GENCODE}/Gencode_mouse/release_M25
recount3/human.gene_sums.G026.gtf.gz ${RECOUNT3}/human/annotations/gene_sums
recount3/human.exon_sums.G026.gtf.gz ${RECOUNT3}/human/annotations/exon_sums
recount3/mouse.gene_sums.M023.gtf.gz ${RECOUNT3}/mouse/annotations/gene_sums
recount3/mouse.exon_sums.M023.gtf.gz ${RECOUNT3}/mouse/annotations/exon_sums
reannotation/exons_from_GTF2monorail_input_BED_file.py ${MONORAIL}
reannotation/sum_by_gene_and_exon.py ${MONORAIL}
reannotation/reannotate.sh ${MONORAIL}
EOF

## -C - resumes partial files; --retry-all-errors is not in older curl versions
get_file() {
    local path=$1 url=$2/$(basename "$1") i
    [[ -s "${path}" ]] && return 0
    for i in 1 2 3 4 5 6; do
        curl -sSf --connect-timeout 30 --speed-limit 1000 --speed-time 60 -C - -o "${path}.part" "${url}" &&
            mv "${path}.part" "${path}" && return 0
        sleep 5
    done
    echo "Failed: ${url}"
    return 1
}
export -f get_file
xargs -n 2 -P 6 bash -c 'get_file "$@"' _ < files.tsv

## GENCODE MD5 sums
for rel in human/release_26 human/release_50 mouse/release_M23 mouse/release_M25; do
    for i in 1 2 3 4 5 6; do
        curl -sSf --connect-timeout 30 --max-time 60 "${GENCODE}/Gencode_${rel}/MD5SUMS" && break
        sleep 5
    done
done > gencode/MD5SUMS.all
(
    cd gencode
    for f in *.gtf.gz; do
        awk -v f="${f}" '$2 == f { print $1 "  " $2 }' MD5SUMS.all
    done > MD5SUMS.wanted
    n=$(find . -name "*.gtf.gz" | wc -l)
    [[ $(wc -l < MD5SUMS.wanted) == "${n}" ]] || { echo "MD5 sums missing"; exit 1; }
    md5sum -c MD5SUMS.wanted
)
gzip -t recount3/*.gtf.gz
ls -lL gencode recount3 reannotation

echo "**** Job ends ****"
date
