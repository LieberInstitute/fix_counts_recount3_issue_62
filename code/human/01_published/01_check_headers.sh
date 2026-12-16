#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=01_check_headers
#SBATCH -c 4
#SBATCH -t 0-12:00:00
#SBATCH -o logs/01_check_headers.%a.txt
#SBATCH -e logs/01_check_headers.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-50%10

## Check that every sample of each recount3 human project is in its published
## files. In mouse, 38 samples in 28 projects were missing from the gene,
## exon and junction files, which made recount3::create_rse() fail.
##
## For each project of 00_list_projects/projects.tsv, compares the samples
## of its recount_project metadata file with:
## * the columns of the header line of its 12 gene and exon files (G026,
##   G029, F006, R109, ERCC and SIRV), which are the samples' external_id.
##   Only the start of each file is downloaded: the first 64 KB, or more if
##   the header line is longer.
## * the rail_id of the samples in its junction ALL.ID file (downloaded
##   whole). Samples without junctions could be missing from it legitimately.
## The number of samples in the metadata is also compared with the one of
## available_projects().
##
## Results, in processed-data/human/01_published/01_check_headers/:
## * headers.<task>.tsv: one row per project and file, with the download
##   status, the date in the file's ##date.generated line, the number of
##   samples in available_projects(), in the metadata and in the file, and the
##   number of samples duplicated, missing (in the metadata, not in the file)
##   and extra (in the file, not in the metadata).
## * samples.<task>.tsv: one row per sample missing, extra or duplicated.
## Each task checks every 50th project.
##
## Usage: sbatch 01_check_headers.sh (or, to test on some projects,
## sbatch --array=1 --export=ALL,PROJECTS="DRP001150 ADIPOSE_TISSUE" 01_check_headers.sh)

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
PROJECTS_TSV="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
OUTDIR="${MAINDIR}/processed-data/human/01_published/01_check_headers"
N_TASKS=50
mkdir -p "${OUTDIR}"
SCRATCH=$(mktemp -d "/tmp/${USER}_01_check_headers_${SLURM_ARRAY_TASK_ID}_XXXXXX")
trap 'rm -rf "${SCRATCH}"' EXIT
export SCRATCH

if [[ -n "${PROJECTS}" ]]; then
    ## Test mode: only the given projects, with separate output files
    suffix="test"
    awk -F'\t' -v p="${PROJECTS}" 'BEGIN { n = split(p, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
        NR > 1 && ($1 in keep)' "${PROJECTS_TSV}" > "${SCRATCH}/projects.tsv"
else
    suffix="${SLURM_ARRAY_TASK_ID}"
    awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" 'NR > 1 && (NR - 2) % n == t - 1' \
        "${PROJECTS_TSV}" > "${SCRATCH}/projects.tsv"
fi
echo "Projects: $(wc -l < "${SCRATCH}/projects.tsv")"

## Download a URL (or its first bytes with a range) and print the HTTP code
download() {
    local url=$1 out=$2 range=$3
    curl -sS --retry 5 --retry-delay 5 ${range:+-r "0-${range}"} -o "${out}" -w '%{http_code}' "${url}" 2> /dev/null || true
}

## Write the header line of a gene or exon file to <out>.line and its
## ##date.generated value to <out>.date; print the status and bytes downloaded
get_header() {
    local url=$1 out=$2 r code size
    for r in 65535 1048575 16777215; do
        code=$(download "${url}" "${out}.gz" "${r}")
        if [[ "${code}" != "200" && "${code}" != "206" ]]; then
            echo -e "http_${code}\t0"
            return
        fi
        size=$(stat -c %s "${out}.gz")
        ## Header line complete if a data line follows it
        gzip -dc "${out}.gz" 2> /dev/null | awk '/^##/ && !h { next } !h { h = $0; next } { print h; exit }' > "${out}.line"
        gzip -dc "${out}.gz" 2> /dev/null | awk -F'=' '/^##date.generated=/ { print $2; exit } !/^##/ { exit }' > "${out}.date"
        if [[ -s "${out}.line" ]]; then
            echo -e "ok\t${size}"
            return
        fi
        ## The whole file was downloaded: a file with a header and no rows
        if ((size <= r)); then
            gzip -dc "${out}.gz" 2> /dev/null | awk '!/^##/ { print; exit }' > "${out}.line"
            if [[ -s "${out}.line" ]]; then echo -e "no_rows\t${size}"; else echo -e "no_header\t${size}"; fi
            return
        fi
    done
    echo -e "header_too_long\t${size}"
}

## Compare the sorted unique ids of the metadata with the ids in a file
## (one per line) and write the counts and the samples
compare_ids() {
    local md_ids=$1 file_ids=$2 project=$3 file=$4 d=$5
    local n_file n_dup
    n_file=$(wc -l < "${file_ids}")
    sort "${file_ids}" | uniq -d > "${d}/dup"
    sort -u "${file_ids}" > "${d}/file_sorted"
    n_dup=$((n_file - $(wc -l < "${d}/file_sorted")))
    comm -23 "${md_ids}" "${d}/file_sorted" > "${d}/missing"
    comm -13 "${md_ids}" "${d}/file_sorted" > "${d}/extra"
    for problem in missing extra dup; do
        awk -v p="${project}" -v f="${file}" -v w="${problem/dup/duplicated}" '{ print p "\t" f "\t" w "\t" $1 }' "${d}/${problem}" >> "${d}/samples.tsv"
    done
    echo -e "${n_file}\t${n_dup}\t$(wc -l < "${d}/missing")\t$(wc -l < "${d}/extra")"
}

check_project() {
    local project fs home n_available lo base d prefix code size st md_n a type out res
    IFS=$'\t' read -r project fs home n_available lo base <<< "$1"
    d="${SCRATCH}/${project}"
    mkdir -p "${d}"
    : > "${d}/samples.tsv"
    prefix="${project}\t${fs}"

    ## The metadata: rail_id and external_id of each sample
    code=$(download "${base}/metadata/${lo}/${project}/${fs}.recount_project.${project}.MD.gz" "${d}/md.gz")
    if [[ "${code}" != "200" ]]; then
        echo -e "${prefix}\tmetadata\thttp_${code}\t\t${n_available}\t\t\t\t\t\t0" > "${d}/headers.tsv"
        return
    fi
    gzip -dc "${d}/md.gz" | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
        { print $c["rail_id"] "\t" $c["external_id"] }' > "${d}/md.tsv"
    cut -f 1 "${d}/md.tsv" | sort -u > "${d}/md_rail"
    cut -f 2 "${d}/md.tsv" | sort -u > "${d}/md_external"
    md_n=$(wc -l < "${d}/md.tsv")
    st=ok
    if [[ ${md_n} -ne $(wc -l < "${d}/md_rail") || ${md_n} -ne $(wc -l < "${d}/md_external") ]]; then st=duplicated_ids; fi
    echo -e "${prefix}\tmetadata\t${st}\t\t${n_available}\t${md_n}\t${md_n}\t\t$((n_available - md_n))\t\t$(stat -c %s "${d}/md.gz")" > "${d}/headers.tsv"

    ## The gene and exon files
    for a in G026 G029 F006 R109 ERCC SIRV; do
        for type in gene_sums exon_sums; do
            out="${d}/${type}.${a}"
            res=$(get_header "${base}/${type}/${lo}/${project}/${fs}.${type}.${project}.${a}.gz" "${out}")
            st=$(cut -f 1 <<< "${res}")
            size=$(cut -f 2 <<< "${res}")
            if [[ "${st}" == "ok" || "${st}" == "no_rows" ]]; then
                tr '\t' '\n' < "${out}.line" | tail -n +2 > "${out}.ids"
                echo -e "${prefix}\t${type}.${a}\t${st}\t$(cat "${out}.date")\t${n_available}\t${md_n}\t$(compare_ids "${d}/md_external" "${out}.ids" "${project}" "${type}.${a}" "${d}")\t${size}" >> "${d}/headers.tsv"
            else
                echo -e "${prefix}\t${type}.${a}\t${st}\t\t${n_available}\t${md_n}\t\t\t\t\t${size}" >> "${d}/headers.tsv"
            fi
            rm -f "${out}.gz"
        done
    done

    ## The junction samples
    out="${d}/junctions.ALL.ID"
    code=$(download "${base}/junctions/${lo}/${project}/${fs}.junctions.${project}.ALL.ID.gz" "${out}.gz")
    if [[ "${code}" == "200" ]]; then
        gzip -dc "${out}.gz" | tail -n +2 > "${out}.ids"
        echo -e "${prefix}\tjunctions.ALL.ID\tok\t\t${n_available}\t${md_n}\t$(compare_ids "${d}/md_rail" "${out}.ids" "${project}" "junctions.ALL.ID" "${d}")\t$(stat -c %s "${out}.gz")" >> "${d}/headers.tsv"
    else
        echo -e "${prefix}\tjunctions.ALL.ID\thttp_${code}\t\t${n_available}\t${md_n}\t\t\t\t\t0" >> "${d}/headers.tsv"
    fi

    ## Add the other id of each listed sample (external_id for rail_id and
    ## the opposite)
    awk -F'\t' 'NR == FNR { ext[$1] = $2; rail[$2] = $1; next }
        { if ($2 == "junctions.ALL.ID") print $0 "\t" $4 "\t" ext[$4]; else print $0 "\t" rail[$4] "\t" $4 }' \
        "${d}/md.tsv" "${d}/samples.tsv" | cut -f 1-3,5,6 > "${d}/samples_ids.tsv"
}
export -f download get_header compare_ids check_project

headers="${OUTDIR}/headers.${suffix}.tsv"
samples="${OUTDIR}/samples.${suffix}.tsv"
echo -e "project\tfile_source\tfile\tstatus\tdate_generated\tn_available\tn_metadata\tn_file\tn_duplicated\tn_missing\tn_extra\tbytes_downloaded" > "${headers}"
echo -e "project\tfile\tproblem\trail_id\texternal_id" > "${samples}"

xargs -d '\n' -P "${SLURM_CPUS_PER_TASK}" -I {} bash -c 'check_project "$1"' _ {} < "${SCRATCH}/projects.tsv"

## Collect the results in the order of the projects
cut -f 1 "${SCRATCH}/projects.tsv" | while read -r project; do
    if [[ -f "${SCRATCH}/${project}/headers.tsv" ]]; then
        cat "${SCRATCH}/${project}/headers.tsv" >> "${headers}"
    else
        echo "No results for ${project}"
    fi
    if [[ -f "${SCRATCH}/${project}/samples_ids.tsv" ]]; then
        cat "${SCRATCH}/${project}/samples_ids.tsv" >> "${samples}"
    fi
done

echo "Files checked: $(($(wc -l < "${headers}") - 1))"
echo "Status:"
tail -n +2 "${headers}" | cut -f 4 | sort | uniq -c
echo "Samples listed: $(($(wc -l < "${samples}") - 1))"
echo "MB downloaded: $(tail -n +2 "${headers}" | awk -F'\t' '{ s += $12 } END { printf "%.1f", s / 1e6 }')"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
