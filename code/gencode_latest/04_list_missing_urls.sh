#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=04_list_missing_urls
#SBATCH -c 8
#SBATCH -t 0-08:00:00
#SBATCH -o logs/04_list_missing_urls.txt
#SBATCH -e logs/04_list_missing_urls.txt

## gencode_latest_counts_plan.md, step 1.2: finds the public all.bw file, and
## its size, of every sample without a BigWig file at JHPCE. It only sends HEAD
## requests to the recount3 files on AWS S3: it does not download any BigWig
## file. The samples are:
## * human and mouse SRA samples without a BigWig file in
##   02_bigwig_summary/samples.tsv.gz
## * all the samples of the LIBD, ega, ANSWER_ALS and TARGET_ALS projects, from
##   their (small) recount3 metadata files
##
## Each sample can be at 2 places, as in data-raw/wrong_counts_projects of
## recount3: <project>/<run lo>/<file> or <project>/<run lo>/<run>/<file>.
##
## Writes, in processed-data/gencode_latest/04_list_missing_urls:
## * urls.tsv.gz: organism, source, project, run, http_code, bytes, url
##   (the last URL tried, for samples without a file)
## * summary.tsv: samples, projects and GB by organism, source and HTTP code
## * by_project.tsv: the same by project
##
## Usage: sbatch 04_list_missing_urls.sh

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
SAMPLES="${MAINDIR}/processed-data/gencode_latest/02_bigwig_summary/samples.tsv.gz"
PROJECTS="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/04_list_missing_urls"
export S3="https://recount-opendata.s3.amazonaws.com/recount3/release"
mkdir -p "${OUTDIR}/metadata"

## organism, source, project, run
zcat "${SAMPLES}" |
    awk -F'\t' -v OFS='\t' 'NR > 1 && $NF !~ /^BigWig file/ { print $1, $2, $3, $4 }' \
    > "${OUTDIR}/wanted.tsv"
awk -F'\t' '$2 ~ /^(LIBD|ega|ANSWER_ALS|TARGET_ALS)$/ { print $1, $2, $5 }' "${PROJECTS}" |
    while read -r project source lo; do
        md="${OUTDIR}/metadata/${source}.recount_project.${project}.MD.gz"
        [[ -s "${md}" ]] || curl -sSf --retry 5 -o "${md}" \
            "${S3}/human/data_sources/${source}/metadata/${lo}/${project}/$(basename "${md}")" < /dev/null
        zcat "${md}" | awk -F'\t' -v OFS='\t' -v s="${source}" -v p="${project}" '
            NR == 1 { for (i = 1; i <= NF; i++) if ($i == "external_id") k = i; if (!k) exit 1; next }
            { print "human", s, p, $k }'
    done >> "${OUTDIR}/wanted.tsv"
echo "Samples to look for:"
cut -f1,2 "${OUTDIR}/wanted.tsv" | sort | uniq -c

head_sample() {
    local organism=$1 source=$2 project=$3 run=$4
    local lo=${project: -2} rlo=${run: -2}
    local base="${S3}/${organism}/data_sources/${source}/base_sums/${lo}/${project}/${rlo^^}"
    local file="${source}.base_sums.${project}_${run}.ALL.bw"
    local url res code bytes
    for url in "${base}/${file}" "${base}/${run}/${file}"; do
        res=$(curl -sI --retry 5 --max-time 60 -w '\nhttp_code %{http_code}\n' "${url}" < /dev/null | tr -d '\r') || true
        code=$(awk '$1 == "http_code" { print $2 }' <<< "${res}")
        bytes=$(awk 'tolower($1) == "content-length:" { print $2 }' <<< "${res}")
        [[ "${code}" == "200" ]] && break
        bytes="NA"
    done
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${organism}" "${source}" "${project}" "${run}" "${code}" "${bytes:-NA}" "${url}"
}
export -f head_sample

## Each line is shorter than the pipe buffer, so parallel writes do not mix
{
    printf 'organism\tsource\tproject\trun\thttp_code\tbytes\turl\n'
    tr '\t' '\n' < "${OUTDIR}/wanted.tsv" |
        xargs -d '\n' -n 4 -P 32 bash -c 'head_sample "$@"' _ | sort
} | gzip > "${OUTDIR}/urls.tsv.gz"

n_wanted=$(wc -l < "${OUTDIR}/wanted.tsv")
n_checked=$(($(zcat "${OUTDIR}/urls.tsv.gz" | wc -l) - 1))
echo "Samples wanted: ${n_wanted}; checked: ${n_checked}"
[[ "${n_wanted}" == "${n_checked}" ]] || { echo "Some samples were not checked"; exit 1; }

## summary by the first n columns and the HTTP code
summarize() {
    zcat "${OUTDIR}/urls.tsv.gz" | awk -F'\t' -v OFS='\t' -v by="$1" '
        NR == 1 { next }
        {
            k = $1 OFS $2 (by == "project" ? OFS $3 : "") OFS $5
            n[k]++
            if ($6 != "NA") gb[k] += $6 / 1e9
            if (!((k, $3) in seen)) { seen[k, $3] = 1; p[k]++ }
        }
        END { for (k in n) printf "%s\t%d\t%d\t%.1f\n", k, n[k], p[k], gb[k] }' | sort
}
{ printf 'organism\tsource\thttp_code\tsamples\tprojects\tgb\n'; summarize source; } > "${OUTDIR}/summary.tsv"
{ printf 'organism\tsource\tproject\thttp_code\tsamples\tprojects\tgb\n'; summarize project; } > "${OUTDIR}/by_project.tsv"
cat "${OUTDIR}/summary.tsv"

echo "**** Job ends ****"
date
