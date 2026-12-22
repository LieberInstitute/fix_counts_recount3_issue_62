#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=07_mm_dimensions
#SBATCH -c 8
#SBATCH -t 0-02:00:00
#SBATCH -o logs/07_mm_dimensions.txt
#SBATCH -e logs/07_mm_dimensions.txt
#SBATCH --mail-type=ALL

## Does any other human project have the BSP2 problem (04_bsp2_junctions.R)?
## There, the junction ALL.MM files have more columns than ALL.ID has rail
## ids, so recount3::create_rse() matches most samples to the wrong column.
## For each project of 01_published/00_list_projects/projects.tsv, this reads
## the dimensions line of its ALL.MM file (only its first 8 KB are
## downloaded) and compares its number of columns with the number of rail
## ids of its ALL.ID file (from 01_published/01_check_headers).
##
## Results, in processed-data/human/02_junctions/07_mm_dimensions/:
## * mm_dimensions.tsv: one row per project, with the download status, the
##   rows, columns and entries of ALL.MM and the rail ids of ALL.ID.
## * summary.tsv: projects by file source and whether the 2 numbers match.
##
## With TYPE=UNIQUE, it does the same for the UNIQUE.MM and UNIQUE.ID files
## (the ALL.ID rail ids come from 01_check_headers, which did not read the
## UNIQUE.ID files, so these are downloaded in full, about 1 KB each), and
## writes mm_dimensions.UNIQUE.tsv and summary.UNIQUE.tsv.
##
## Usage: sbatch 07_mm_dimensions.sh (or, for the UNIQUE files,
## sbatch -o logs/07_mm_dimensions.UNIQUE.txt -e logs/07_mm_dimensions.UNIQUE.txt --export=ALL,TYPE=UNIQUE 07_mm_dimensions.sh)

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
PROJECTS_TSV="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
HEADERS="${MAINDIR}/processed-data/human/01_published/01_check_headers"
OUTDIR="${MAINDIR}/processed-data/human/02_junctions/07_mm_dimensions"
mkdir -p "${OUTDIR}"
TYPE="${TYPE:-ALL}"
SUF=""
[[ "${TYPE}" != "ALL" ]] && SUF=".${TYPE}"
export TYPE
TMP=$(mktemp -d "${OUTDIR}/tmp_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT
export TMP

mm_dims() {
    local project=$1 fs=$2 lo=$3 base=$4
    local url="${base}/junctions/${lo}/${project}/${fs}.junctions.${project}.${TYPE}.MM.gz"
    local f="${TMP}/${project}.gz" code dims
    code=$(curl -sS --retry 5 --retry-delay 5 -r 0-8191 -o "${f}" -w '%{http_code}' "${url}" 2> /dev/null || true)
    if [[ "${code}" == "200" || "${code}" == "206" ]]; then
        dims=$( (gzip -dc "${f}" 2> /dev/null || true) | awk '!/^%/ { print $1 "\t" $2 "\t" $3; exit }')
        [[ -z "${dims}" ]] && dims=$'NA\tNA\tNA'
        echo -e "${project}\t${fs}\tok\t${dims}"
    else
        echo -e "${project}\t${fs}\thttp_${code}\tNA\tNA\tNA"
    fi
    rm -f "${f}"
    ## Rail ids of the ID file, for types other than ALL
    if [[ "${TYPE}" != "ALL" ]]; then
        code=$(curl -sS --retry 5 --retry-delay 5 -o "${f}" -w '%{http_code}' "${url%.MM.gz}.ID.gz" 2> /dev/null || true)
        if [[ "${code}" == "200" ]]; then
            echo -e "${project}\t$( (gzip -dc "${f}" 2> /dev/null || true) | tail -n +2 | wc -l)" >> "${TMP}/id.${project}.tsv"
        fi
        rm -f "${f}"
    fi
}
export -f mm_dims

awk -F'\t' -v OFS='\t' 'NR > 1 { print $1, $2, $5, $6 }' "${PROJECTS_TSV}" |
    parallel -j "${SLURM_CPUS_PER_TASK:-4}" --colsep '\t' mm_dims {1} {2} {3} {4} > "${TMP}/mm.tsv"

## Rail ids in ALL.ID, from 01_check_headers, or in the ID files read above
if [[ "${TYPE}" == "ALL" ]]; then
    cat "${HEADERS}"/headers.*.tsv | awk -F'\t' -v OFS='\t' '$3 == "junctions.ALL.ID" && $4 == "ok" { print $1, $8 }' > "${TMP}/id.tsv"
else
    find "${TMP}" -name 'id.*.tsv' -exec cat {} + > "${TMP}/id.tsv"
fi

{
    echo -e "project\tfile_source\tmm_status\tmm_rows\tmm_columns\tmm_entries\tid_rail_ids"
    awk -F'\t' -v OFS='\t' 'NR == FNR { id[$1] = $2; next } { print $0, ($1 in id ? id[$1] : "NA") }' "${TMP}/id.tsv" "${TMP}/mm.tsv" | sort
} > "${OUTDIR}/mm_dimensions${SUF}.tsv"

awk -F'\t' -v OFS='\t' 'NR > 1 {
    if ($3 != "ok") s = "no_mm_file (" $3 ")"
    else if ($5 == "NA") s = "mm_header_not_read"
    else if ($7 == "NA") s = "no_id_file"
    else if ($5 == $7) s = "columns_equal_rail_ids"
    else if ($5 > $7) s = "more_columns_than_rail_ids"
    else s = "fewer_columns_than_rail_ids"
    n[$2 "\t" s]++
}
END { print "file_source", "comparison", "projects"; for (k in n) print k, n[k] }' "${OUTDIR}/mm_dimensions${SUF}.tsv" | sort > "${OUTDIR}/summary${SUF}.tsv"
cat "${OUTDIR}/summary${SUF}.tsv"
echo "Projects whose ${TYPE}.MM columns differ from their ${TYPE}.ID rail ids:"
awk -F'\t' 'NR == 1 || ($5 != "NA" && $7 != "NA" && $5 != $7)' "${OUTDIR}/mm_dimensions${SUF}.tsv"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.5
