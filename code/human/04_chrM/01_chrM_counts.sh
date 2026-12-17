#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=01_chrM_counts
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH -o logs/01_chrM_counts.%a.txt
#SBATCH -e logs/01_chrM_counts.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-100%20

## Step 1.3 of human_plan.md: collect, for every recount3 human project, the
## chrM rows of its published G026 gene and exon sums, and for every sample
## with per-run files at JHPCE, the chrM rows of its all.exon_bw_count file,
## for 02_compare_chrM.R to compare them.
##
## * The published G026 gene_sums and exon_sums files are streamed from the
##   AWS mirror (340.5 GB in total, 00_published_sizes.sh) and only their
##   chrM rows are kept: the 37 G026 chrM genes, and the exons whose id starts
##   with chrM|. They are written in long format.
## * The per-run all.exon_bw_count file of each finished attempt whose all
##   exon file is complete, or empty because no read aligned (attempts.tsv.gz
##   of ../03_per_run/05_summarize_scan*, for SRA, GTEx and TCGA), is
##   decompressed and its chrM rows (disjoint exons) are kept. These
##   are disjoint within each strand only (plus and minus strand pieces
##   overlap, and some have the same coordinates), and the files have no
##   strand column, so the strand is taken from the same row of
##   hg38_unify/exons.w_header.bed.gz: ../03_per_run/01_scan_runs.sh checked
##   that every file has its rows in that order.
##
## Results, in processed-data/human/04_chrM/01_chrM_counts/:
## * published_genes.<task>.tsv.gz: project, file_source, sample (the id in
##   the file header), gene_id, count
## * published_exons.<task>.tsv.gz: project, file_source, sample, exon_id,
##   count
## * per_run.<task>.tsv.gz: project, run, backup_dir, attempt, start, end,
##   strand, coverage (chrM disjoint exons, 0-based start)
## * attempts.<task>.tsv: project, run, backup_dir, attempt of the per-run
##   files read
## * files.<task>.tsv: project, file_source, type, status of the stream (exit
##   status of curl and gzip, 0:0 if complete), rows kept
## * skipped.<task>.tsv: project, file_source of the projects without per-run
##   files at JHPCE (the SRA projects added after 2020, LIBD, ega, ANSWER_ALS
##   and TARGET_ALS), whose published files are not streamed, as there is
##   nothing here to compare them with (21.3 GB)
## Each task handles every 100th project of
## ../../../processed-data/human/01_published/00_list_projects/projects.tsv.
##
## Usage: sbatch 01_chrM_counts.sh (or, to test on some projects,
## sbatch --array=1 --export=ALL,PROJECTS="SRP149665" 01_chrM_counts.sh)

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"
echo "Node name: ${HOSTNAME}"

MAINDIR=$(git rev-parse --show-toplevel)
RECOUNT3=$(readlink -f "${MAINDIR}/raw-data/recount3")
PROJECTS_TSV="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
SCAN="${MAINDIR}/processed-data/human/03_per_run"
OUTDIR="${MAINDIR}/processed-data/human/04_chrM/01_chrM_counts"
N_TASKS=100
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "/tmp/${USER}_01_chrM_counts_${SLURM_ARRAY_TASK_ID}_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT

## The 37 chrM genes of G026, without the annotation suffix
awk -F'\t' '$1 == "chrM" && $10 ~ /\.G026$/ { sub(/\.G026$/, "", $10); print $10 }' \
    "${RECOUNT3}/monorail-external/hg38_unify/disjoint2exons2genes.bed" | sort -u > "${TMP}/chrM_genes.txt"
echo "chrM G026 genes: $(wc -l < "${TMP}/chrM_genes.txt")"

## Strand of the chrM disjoint exons, in the order of the exon files
zcat "${RECOUNT3}/monorail-external/hg38_unify/exons.w_header.bed.gz" | awk -F'\t' 'NR > 1 && $1 == "chrM" { print $2 "\t" $3 "\t" $6 }' > "${TMP}/chrM_strands.tsv"
echo "chrM disjoint exons: $(wc -l < "${TMP}/chrM_strands.tsv")"

## Projects of this task
if [[ -n "${PROJECTS}" ]]; then
    suffix="test"
    awk -F'\t' -v p="${PROJECTS}" 'BEGIN { n = split(p, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
        NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
        ($c["project"] in keep) { print $c["project"] "\t" $c["file_source"] "\t" $c["lo"] "\t" $c["base_url"] }' "${PROJECTS_TSV}" > "${TMP}/projects.tsv"
else
    suffix="${SLURM_ARRAY_TASK_ID}"
    awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
        (NR - 2) % n == t - 1 { print $c["project"] "\t" $c["file_source"] "\t" $c["lo"] "\t" $c["base_url"] }' "${PROJECTS_TSV}" > "${TMP}/projects.tsv"
fi
echo "Projects: $(wc -l < "${TMP}/projects.tsv")"

## Finished attempts of the samples of these projects whose all exon file is
## complete, or empty because no read aligned
for s in "" _gtex _tcga; do
    f="${SCAN}/05_summarize_scan${s}/attempts.tsv.gz"
    if [[ -e "${f}" ]]; then
        zcat "${f}" | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
            $c["status"] == "complete" || $c["status"] == "no reads aligned" || ($c["exon_all_status"] == "ok" && $c["exon_all_coordinates_match"] == "yes") {
                print $c["project"] "\t" $c["run"] "\t" $c["backup_dir"] "\t" $c["attempt"] }'
    else
        echo "Missing ${f}" >&2
    fi
done | awk -F'\t' 'NR == FNR { keep[$1] = 1; next } ($1 in keep)' "${TMP}/projects.tsv" - > "${TMP}/attempts.tsv"
echo "Attempts to read: $(wc -l < "${TMP}/attempts.tsv")"

## Skip the projects without per-run files at JHPCE
{
    echo -e "project\tfile_source"
    awk -F'\t' 'NR == FNR { has[$1] = 1; next } !($1 in has) { print $1 "\t" $2 }' "${TMP}/attempts.tsv" "${TMP}/projects.tsv"
} > "${OUTDIR}/skipped.${suffix}.tsv"
awk -F'\t' 'NR == FNR { has[$1] = 1; next } ($1 in has)' "${TMP}/attempts.tsv" "${TMP}/projects.tsv" > "${TMP}/projects_kept.tsv"
mv "${TMP}/projects_kept.tsv" "${TMP}/projects.tsv"
echo "Projects skipped, without per-run files: $(($(wc -l < "${OUTDIR}/skipped.${suffix}.tsv") - 1)); projects to stream: $(wc -l < "${TMP}/projects.tsv")"
{
    echo -e "project\trun\tbackup_dir\tattempt"
    cat "${TMP}/attempts.tsv"
} > "${OUTDIR}/attempts.${suffix}.tsv"

## chrM rows of a published file, in long format; prints the exit status of
## curl and of gzip (0:0 if the whole file was read)
published_chrM() {
    local url=$1 project=$2 fs=$3 type=$4 out=$5 st
    curl -sSf --retry 5 --retry-delay 5 "${url}" 2> /dev/null | gzip -dc 2> /dev/null | awk -F'\t' -v p="${project}" -v fs="${fs}" -v type="${type}" -v genes="${TMP}/chrM_genes.txt" '
        BEGIN { if (type == "gene_sums") while ((getline g < genes) > 0) keep[g] = 1 }
        /^##/ { next }
        !h { for (i = 2; i <= NF; i++) s[i] = $i; h = 1; next }
        (type == "gene_sums" && ($1 in keep)) || (type == "exon_sums" && $1 ~ /^chrM\|/) {
            for (i = 2; i <= NF; i++) print p "\t" fs "\t" s[i] "\t" $1 "\t" $i
        }' > "${out}"
    st=("${PIPESTATUS[@]}")
    echo "${st[0]}:${st[1]}"
}

pub_genes="${TMP}/published_genes.tsv"
pub_exons="${TMP}/published_exons.tsv"
files="${OUTDIR}/files.${suffix}.tsv"
: > "${pub_genes}"
: > "${pub_exons}"
echo -e "project\tfile_source\ttype\tstatus\trows" > "${files}"
while IFS=$'\t' read -r project fs lo base; do
    for type in gene_sums exon_sums; do
        out="${TMP}/one.tsv"
        code=$(published_chrM "${base}/${type}/${lo}/${project}/${fs}.${type}.${project}.G026.gz" "${project}" "${fs}" "${type}" "${out}")
        echo -e "${project}\t${fs}\t${type}\t${code}\t$(wc -l < "${out}")" >> "${files}"
        if [[ "${type}" == "gene_sums" ]]; then cat "${out}" >> "${pub_genes}"; else cat "${out}" >> "${pub_exons}"; fi
    done
done < "${TMP}/projects.tsv"
{
    echo -e "project\tfile_source\tsample\tgene_id\tcount"
    cat "${pub_genes}"
} | gzip -n > "${OUTDIR}/published_genes.${suffix}.tsv.gz"
{
    echo -e "project\tfile_source\tsample\texon_id\tcount"
    cat "${pub_exons}"
} | gzip -n > "${OUTDIR}/published_exons.${suffix}.tsv.gz"
echo "Published files by type and stream status:"
tail -n +2 "${files}" | cut -f 3,4 | sort | uniq -c

## chrM rows of the per-run exon files, one temporary file per attempt so
## that the parallel processes do not mix their lines
per_run_chrM() {
    local project run d attempt f
    IFS=$'\t' read -r project run d attempt <<< "$1"
    f=$(ls "${d}/${attempt}/"*.all.exon_bw_count.zst)
    zstd -dc "${f}" | awk -F'\t' -v x="${project}\t${run}\t${d}\t${attempt}" -v strands="${TMP}/chrM_strands.tsv" '
        BEGIN { while ((getline l < strands) > 0) { split(l, a, "\t"); k++; st[k] = a[1] "\t" a[2]; sd[k] = a[3] } }
        $1 == "chrM" { i++; if (st[i] != $2 "\t" $3) { print "row order differs in " x > "/dev/stderr"; exit 1 }; print x "\t" $2 "\t" $3 "\t" sd[i] "\t" $4 }' > "${TMP}/per_run/${run}.${attempt}.tsv"
}
export -f per_run_chrM
export TMP
mkdir -p "${TMP}/per_run"
xargs -d '\n' -P "${SLURM_CPUS_PER_TASK:-1}" -I {} bash -c 'per_run_chrM "$1"' _ {} < "${TMP}/attempts.tsv"
echo "Per-run files read: $(find "${TMP}/per_run" -name "*.tsv" | wc -l)"
{
    echo -e "project\trun\tbackup_dir\tattempt\tstart\tend\tstrand\tcoverage"
    find "${TMP}/per_run" -name "*.tsv" -exec cat {} +
} | gzip -n > "${OUTDIR}/per_run.${suffix}.tsv.gz"
echo "Per-run chrM rows: $(($(zcat "${OUTDIR}/per_run.${suffix}.tsv.gz" | wc -l) - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
