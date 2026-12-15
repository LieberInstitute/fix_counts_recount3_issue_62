#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=01_unify
#SBATCH -c 8
#SBATCH -t 2-00:00:00
#SBATCH -o logs/01_unify.%a.txt
#SBATCH -e logs/01_unify.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-1%1

## Re-run the recount-unify (Monorail unifier) gene and exon sums for one
## recount3 mouse project per array task, from the per-run recount-pump
## outputs backed up at /dcs04/hansen/data/recount3/mouse_tranche_backups.
##
## By default it runs the test list (SRP170963, the project reported in
## https://github.com/LieberInstitute/recount3/issues/62). To run all projects
## one at a time (%1), as Chris Wilks suggested to keep the IO on the shared
## file systems low:
##
##   N=$(wc -l < ../../processed-data/02_unify/00_make_project_lists/projects_all.txt)
##   sbatch --array=1-${N}%1 --export=ALL,PROJECTS_FILE=projects_all.txt 01_unify.sh

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load Singularity. We use 3.11.4 since the default (4.5.1) needs --userns
## to run images at JHPCE.
module load singularity/3.11.4

## List current modules for reproducibility
module list

MAINDIR=$(git rev-parse --show-toplevel)
PROJECTS_FILE="${MAINDIR}/processed-data/02_unify/00_make_project_lists/${PROJECTS_FILE:-projects_test.txt}"
PROJECT=$(awk -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i' "${PROJECTS_FILE}")
if [[ -z "${PROJECT}" ]]; then
    echo "No project for task ${SLURM_ARRAY_TASK_ID} in ${PROJECTS_FILE}"
    exit 1
fi
LO=${PROJECT: -2}
echo "Project: ${PROJECT}"

OUTDIR="${MAINDIR}/processed-data/02_unify/01_unify/${LO}/${PROJECT}"
if [[ -f "${OUTDIR}/01_unify_done.txt" ]]; then
    echo "Already done: ${OUTDIR}/01_unify_done.txt exists"
    exit 0
fi

## Inputs from 01_setup
UNIFY_VERSION="1.1.1"
SIF="${MAINDIR}/processed-data/01_setup/01_get_unify_image/recount-unify_${UNIFY_VERSION}.sif"
RUNNER="${MAINDIR}/processed-data/01_setup/01_get_unify_image/run_recount_unify.sh"
REFS="${MAINDIR}/processed-data/01_setup/02_get_unify_refs"
## Resolve the raw-data soft link: the container needs the real path
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
RECOUNT3_URL="http://duffel.rail.bio/recount3/mouse/data_sources/sra"

## Work on the node's local disk, then copy the final files to dcs07
SCRATCH=$(mktemp -d "/tmp/${USER}_01_unify_${PROJECT}_XXXXXX")
WORKDIR="${SCRATCH}/working"
mkdir -p "${WORKDIR}/input_from_pump"
df -h /tmp
cleanup() {
    status=$?
    if [[ ${status} -ne 0 ]]; then
        ## Keep the small logs to help figure out what went wrong
        FAILDIR="${OUTDIR}/failed_${SLURM_JOB_ID}"
        mkdir -p "${FAILDIR}"
        find "${SCRATCH}" -maxdepth 3 -type f -size -50M \
            \( -name "*.txt" -o -name "*.run" -o -name "*.err*" -o -name "*.log" -o -name "*.tsv" -o -name "*.json" \) \
            -exec cp {} "${FAILDIR}/" \;
        echo "Failed with status ${status}, logs copied to ${FAILDIR}"
    fi
    rm -rf "${SCRATCH}"
}
trap cleanup EXIT

## Samples (runs) in the published recount3 files for this project. Some
## projects have more runs in the backups than samples in recount3, so the
## list comes from the recount3 metadata, not from the backups.
curl -sSfL "${RECOUNT3_URL}/metadata/${LO}/${PROJECT}/sra.sra.${PROJECT}.MD.gz" |
    zcat |
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        { print $col["study"] "\t" $col["external_id"] }' > "${SCRATCH}/samples_recount3.tsv"
echo "Samples in recount3: $(wc -l < "${SCRATCH}/samples_recount3.tsv")"

## Find the recount-pump outputs for each run: exactly one backup directory
## with exactly one finished attempt
shopt -s nullglob
echo -e "run\treason" > "${SCRATCH}/excluded_runs.tsv"
: > "${SCRATCH}/candidates.tsv"
while IFS=$'\t' read -r study run; do
    rlo=${run: -2}
    rundirs=("${BACKUPS}"/sra_mouse_v1_*/"${LO}/${study}/${rlo}/${run}")
    if [[ ${#rundirs[@]} -ne 1 ]]; then
        echo -e "${run}\t${#rundirs[@]} backup directories" >> "${SCRATCH}/excluded_runs.tsv"
        continue
    fi
    attempts=("${rundirs[0]}"/*_att*.done)
    if [[ ${#attempts[@]} -ne 1 ]]; then
        echo -e "${run}\t${#attempts[@]} finished attempts" >> "${SCRATCH}/excluded_runs.tsv"
        continue
    fi
    attempt_dir="${rundirs[0]}/$(basename "${attempts[0]}" .done)"
    echo -e "${study}\t${run}\t${attempt_dir}" >> "${SCRATCH}/candidates.tsv"
done < "${SCRATCH}/samples_recount3.tsv"
shopt -u nullglob

## Check that the exon sums files of each run are complete. The unifier pastes
## the per-run files side by side without checking their lengths, so a
## truncated file shifts the counts of the samples that follow it, from the row
## where the file ends. We found this for SRR8249435 in SRP170963, whose files
## end in the middle of chrY. Such runs are rebuilt from their BigWig files
## below.
NUM_EXONS=$(zcat "${REFS}/grcm38_unify/exons.w_header.bed.gz" | tail -n +2 | wc -l)
echo "Exons per run: ${NUM_EXONS}"
check_exon_file() {
    local rows=-1
    if [[ -s "$1" ]] && zstd -t -q "$1" 2> /dev/null; then
        rows=$(zstd -dc "$1" | wc -l)
    fi
    echo -e "$1\t${rows}"
}
export -f check_exon_file
awk -F'\t' '{ print $3 "/" $2 "!" $1 "!grcm38!sra.all.exon_bw_count.zst";
    print $3 "/" $2 "!" $1 "!grcm38!sra.unique.exon_bw_count.zst" }' "${SCRATCH}/candidates.tsv" |
    xargs -d '\n' -P "${SLURM_CPUS_PER_TASK}" -I {} bash -c 'check_exon_file "$1"' _ {} > "${SCRATCH}/exon_file_checks.tsv"

## Rebuild the exon sums files of a run from its BigWig coverage files, with
## the same megadepth version that the unifier uses for its own checks. The
## exon_bw_count files have the coverage sums over the disjoint exons in
## exons.w_header.bed.gz, and the BigWig files have the same coverage, so
## megadepth reproduces them exactly: we checked this on 5 complete runs of
## SRP170963 (all 710,078 rows, all and unique), and bigwig_controls.tsv checks
## it again on complete runs of each project. Genes that overlap each other are
## handled later by the unifier (rejoin), exactly as for the other runs, since
## the rebuilt files have the same disjoint exon rows.
##
## Usage: rebuild_run study run attempt_dir output_dir
## Writes <run>!<study>!grcm38!sra.{all,unique}.exon_bw_count.zst (and
## bamcount_auc.tsv if the original is empty) plus rebuilt.tsv to output_dir.
## Intermediate files stay there too, and are deleted with ${SCRATCH}. Returns
## 1 and prints the reason if the rebuild is not possible or does not match
## the rows that the original (truncated) file has.
EXONS_BED="${SCRATCH}/exons.bed"
zcat "${REFS}/grcm38_unify/exons.w_header.bed.gz" | tail -n +2 | cut -f 1-3 > "${EXONS_BED}"
MEGADEPTH=(singularity exec -B "${BACKUPS}" "${SIF}" /recount-unify/rejoin/megadepth120)
echo "megadepth version: $("${MEGADEPTH[@]}" --version 2>&1 | head -n 1)"
rebuild_run() {
    local study=$1 run=$2 attempt_dir=$3 out=$4
    local prefix="${run}!${study}!grcm38!sra"
    local type bw orig new n_orig n_new all_annotated unique_annotated all_auc unique_auc auc_rebuilt=no
    mkdir -p "${out}"
    : > "${out}/rebuilt.tsv"
    for type in all unique; do
        bw="${attempt_dir}/${prefix}.${type}.bw"
        orig="${attempt_dir}/${prefix}.${type}.exon_bw_count.zst"
        new="${out}/${prefix}.${type}.exon_bw_count"
        if [[ ! -s "${bw}" ]]; then
            echo "no ${type} BigWig file to rebuild from"
            return 1
        fi
        if ! "${MEGADEPTH[@]}" "${bw}" --annotation "${EXONS_BED}" --op sum \
            --no-annotation-stdout --prefix "${out}/${type}" > "${out}/${type}.megadepth.log" 2>&1; then
            echo "megadepth failed on the ${type} BigWig file"
            return 1
        fi
        ## Same exons in the same order as the BED file
        if ! cut -f 1-3 "${out}/${type}.annotation.tsv" | cmp -s - "${EXONS_BED}"; then
            echo "megadepth rows differ from the exons BED file (${type})"
            return 1
        fi
        ## megadepth writes sums like 123.00: they have to be whole numbers
        if ! awk -F'\t' 'BEGIN { OFS = "\t" }
            $4 !~ /^[0-9]+(\.0+)?$/ { exit 1 }
            { sub(/\.0+$/, "", $4); print $1, $2, $3, $4 }' "${out}/${type}.annotation.tsv" > "${new}"; then
            echo "megadepth sums are not whole numbers (${type})"
            return 1
        fi
        ## The complete rows of the original file have to match exactly
        n_orig=$( (zstd -dc "${orig}" 2> /dev/null || true) | wc -l)
        n_new=$(wc -l < "${new}")
        if ! cmp -s <( (zstd -dc "${orig}" 2> /dev/null || true) | head -n "${n_orig}") <(head -n "${n_orig}" "${new}"); then
            echo "rebuilt ${type} rows differ from the ${n_orig} rows of the original file"
            return 1
        fi
        zstd -q -f --rm "${new}"
        echo -e "${run}\t${type}\t${n_orig}\t${n_orig}\t${n_new}" >> "${out}/rebuilt.tsv"
    done
    ## The unifier QC reads the AUC file. If it is empty (as for SRR8249435),
    ## rebuild it: for complete runs, ALL_READS_ALL_BASES and
    ## UNIQUE_READS_ALL_BASES equal the BigWig AUCs, and the ANNOTATED_BASES
    ## lines equal the exon sums totals (checked on SRR8249414).
    if [[ ! -s "${attempt_dir}/${prefix}.bamcount_auc.tsv" ]]; then
        all_annotated=$(zstd -dc "${out}/${prefix}.all.exon_bw_count.zst" | awk '{ s += $4 } END { printf "%.0f", s }')
        unique_annotated=$(zstd -dc "${out}/${prefix}.unique.exon_bw_count.zst" | awk '{ s += $4 } END { printf "%.0f", s }')
        all_auc=$("${MEGADEPTH[@]}" "${attempt_dir}/${prefix}.all.bw" 2> /dev/null | awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }')
        unique_auc=$("${MEGADEPTH[@]}" "${attempt_dir}/${prefix}.unique.bw" 2> /dev/null | awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }')
        if [[ -z "${all_auc}" || -z "${unique_auc}" ]]; then
            echo "could not compute the BigWig AUCs"
            return 1
        fi
        printf "ALL_READS_ANNOTATED_BASES\t%s\nUNIQUE_READS_ANNOTATED_BASES\t%s\nALL_READS_ALL_BASES\t%s\nUNIQUE_READS_ALL_BASES\t%s\n" \
            "${all_annotated}" "${unique_annotated}" "${all_auc}" "${unique_auc}" > "${out}/${prefix}.bamcount_auc.tsv"
        auc_rebuilt=yes
    fi
    awk -v a="${auc_rebuilt}" 'BEGIN { OFS = "\t" } { print $0, a }' "${out}/rebuilt.tsv" > "${out}/rebuilt_runs_row.tsv"
}

## Check that megadepth reproduces the exon sums files of a few complete runs
## of this project exactly, before trusting it for the incomplete ones
N_BIGWIG_CONTROLS=${N_BIGWIG_CONTROLS:-2}
echo -e "run\ttype\trows\tidentical_to_original" > "${SCRATCH}/bigwig_controls.tsv"
complete_runs=$(awk -F'\t' -v n="${NUM_EXONS}" '$2 == n { k = split($1, p, "/"); split(p[k], q, "!"); c[q[1]]++ }
    END { for (r in c) if (c[r] == 2) print r }' "${SCRATCH}/exon_file_checks.tsv" | sort)
for run in $(echo "${complete_runs}" | shuf -n "${N_BIGWIG_CONTROLS}" --random-source=<(yes)); do
    read -r study attempt_dir < <(awk -F'\t' -v r="${run}" '$2 == r { print $1 "\t" $3 }' "${SCRATCH}/candidates.tsv")
    prefix="${run}!${study}!grcm38!sra"
    if [[ ! -s "${attempt_dir}/${prefix}.all.bw" || ! -s "${attempt_dir}/${prefix}.unique.bw" ]]; then
        echo -e "${run}\tall,unique\tNA\tno BigWig files" >> "${SCRATCH}/bigwig_controls.tsv"
        continue
    fi
    if ! reason=$(rebuild_run "${study}" "${run}" "${attempt_dir}" "${SCRATCH}/controls/${run}"); then
        echo "BigWig control ${run} failed: ${reason}"
        exit 1
    fi
    for type in all unique; do
        if cmp -s <(zstd -dc "${attempt_dir}/${prefix}.${type}.exon_bw_count.zst") \
            <(zstd -dc "${SCRATCH}/controls/${run}/${prefix}.${type}.exon_bw_count.zst"); then
            echo -e "${run}\t${type}\t${NUM_EXONS}\tyes" >> "${SCRATCH}/bigwig_controls.tsv"
        else
            echo -e "${run}\t${type}\t${NUM_EXONS}\tno" >> "${SCRATCH}/bigwig_controls.tsv"
            echo "BigWig control ${run} ${type}: megadepth does not reproduce the exon sums file"
            exit 1
        fi
    done
done
cat "${SCRATCH}/bigwig_controls.tsv"

## Link the recount-pump outputs of each run with the directory layout the
## unifier expects: study_loworder/study/run_loworder/run/<attempt directory>
## We make real directories and link each file: some unifier steps use "find"
## without -L, which would not enter linked directories. Runs with incomplete
## exon sums files use the files rebuilt from their BigWig files instead.
echo -e "study_id\tsample_id" > "${SCRATCH}/manifest.tsv"
echo -e "run\ttype\trows_in_original\trows_matching_original\trows_rebuilt\tauc_file_rebuilt" > "${SCRATCH}/rebuilt_runs.tsv"
while IFS=$'\t' read -r study run attempt_dir; do
    bad=$(awk -F'\t' -v prefix="${attempt_dir}/${run}!" -v n="${NUM_EXONS}" \
        'index($1, prefix) == 1 && $2 != n { split($1, p, "!"); printf "%s %s rows; ", p[4], $2 }' \
        "${SCRATCH}/exon_file_checks.tsv")
    good=$(awk -F'\t' -v prefix="${attempt_dir}/${run}!" -v n="${NUM_EXONS}" \
        'index($1, prefix) == 1 && $2 == n' "${SCRATCH}/exon_file_checks.tsv" | wc -l)
    rlo=${run: -2}
    linkdir="${WORKDIR}/input_from_pump/${LO}/${study}/${rlo}/${run}/$(basename "${attempt_dir}")"
    if [[ -n "${bad}" || ${good} -ne 2 ]]; then
        echo "Rebuilding the exon sums of ${run} from its BigWig files (${bad})"
        rebuilt="${SCRATCH}/rebuilt/${run}"
        if ! reason=$(rebuild_run "${study}" "${run}" "${attempt_dir}" "${rebuilt}"); then
            echo -e "${run}\tincomplete exon_bw_count files: ${bad}and ${reason}" >> "${SCRATCH}/excluded_runs.tsv"
            continue
        fi
        cat "${rebuilt}/rebuilt_runs_row.tsv" >> "${SCRATCH}/rebuilt_runs.tsv"
        prefix="${run}!${study}!grcm38!sra"
        mkdir -p "${linkdir}"
        for f in "${attempt_dir}"/*; do
            [[ -e "${rebuilt}/$(basename "${f}")" ]] || ln -s "${f}" "${linkdir}/"
        done
        ## Copies, not links: the container sees the working directory, but
        ## maybe not the rest of ${SCRATCH}
        for f in "${rebuilt}/${prefix}".{all,unique}.exon_bw_count.zst "${rebuilt}/${prefix}.bamcount_auc.tsv"; do
            if [[ -e "${f}" ]]; then cp "${f}" "${linkdir}/"; fi
        done
    else
        mkdir -p "${linkdir}"
        ln -s "${attempt_dir}"/* "${linkdir}/"
    fi
    touch "${linkdir}.done"
    echo -e "${study}\t${run}" >> "${SCRATCH}/manifest.tsv"
done < "${SCRATCH}/candidates.tsv"
NUM_REBUILT=$(tail -n +2 "${SCRATCH}/rebuilt_runs.tsv" | cut -f 1 | sort -u | wc -l)
echo "Samples rebuilt from BigWig files: ${NUM_REBUILT}"
cat "${SCRATCH}/rebuilt_runs.tsv"

NUM_SAMPLES=$(($(wc -l < "${SCRATCH}/manifest.tsv") - 1))
NUM_EXCLUDED=$(($(wc -l < "${SCRATCH}/excluded_runs.tsv") - 1))
echo "Samples to unify: ${NUM_SAMPLES}"
echo "Samples excluded: ${NUM_EXCLUDED}"
cat "${SCRATCH}/excluded_runs.tsv"
if [[ ${NUM_SAMPLES} -eq 0 ]]; then
    echo "No samples left to unify, stopping"
    exit 1
fi

## Run the unifier for the gene and exon sums only (junctions were not
## affected by issue 62, as far as we know). SKIP_FIND=1 skips the runner's
## hard links (which need the same file system as the pump outputs) since we
## made the links above. The links point to /dcs04, which we bind into the
## container at the same path.
export SKIP_FIND=1
export SKIP_JUNCTIONS=1
export SINGULARITY_BIND="${BACKUPS}"
export APPTAINER_BIND="${BACKUPS}"
## Singularity mounts our home directory: ignore any Python packages installed
## there (~/.local), which break the container's Python
export PYTHONNOUSERSITE=1
## The runner's last "mv" fails when junctions are skipped (no junction
## files), so we check for success ourselves below.
set +e
bash "${RUNNER}" "${SIF}" grcm38 "${REFS}" "${WORKDIR}" "${BACKUPS}" \
    "${SCRATCH}/manifest.tsv" "${SLURM_CPUS_PER_TASK}" "sra:101" \
    > "${SCRATCH}/run_recount_unify.log" 2>&1
runner_status=$?
set -e
echo "run_recount_unify.sh exit status: ${runner_status}"
tail -n 30 "${SCRATCH}/run_recount_unify.log"

if ! grep -q "^SUCCESS$" "${SCRATCH}/run_recount_unify.log"; then
    echo "The unifier did not finish"
    exit 1
fi

## Copy the results: the per-study gene and exon sums, the sample ids, and
## the unifier logs and checks (without the large intermediate files)
mkdir -p "${OUTDIR}"
cp "${SCRATCH}"/{samples_recount3.tsv,manifest.tsv,excluded_runs.tsv,exon_file_checks.tsv,rebuilt_runs.tsv,bigwig_controls.tsv,run_recount_unify.log} "${OUTDIR}/"
## Keep the per-run files rebuilt from BigWig files (about 10 MB per run)
if [[ ${NUM_REBUILT} -gt 0 ]]; then
    rsync -rlt --include "*/" --include "*.exon_bw_count.zst" --include "*.bamcount_auc.tsv" --include "rebuilt_runs_row.tsv" \
        --exclude "*" "${SCRATCH}/rebuilt/" "${OUTDIR}/rebuilt_from_bigwig/"
fi
rsync -rlt "${WORKDIR}/gene_sums_per_study/${LO}/${PROJECT}/" "${OUTDIR}/gene_sums/"
rsync -rlt "${WORKDIR}/exon_sums_per_study/${LO}/${PROJECT}/" "${OUTDIR}/exon_sums/"
rsync -rlt --exclude "staging/" --exclude "input_from_pump/" --exclude "links/" \
    --exclude ".snakemake/" --exclude "*.pasted.gz" --exclude "*.pre_existing" --exclude "*.rejoined.tsv.gz" \
    --exclude "gene_sums_per_study/" --exclude "exon_sums_per_study/" \
    "${WORKDIR}/run_files/" "${OUTDIR}/run_files/"
[[ -f "${WORKDIR}/ids.tsv" ]] && cp "${WORKDIR}/ids.tsv" "${OUTDIR}/"
ls -lhR "${OUTDIR}/gene_sums" "${OUTDIR}/exon_sums"
du -sh "${OUTDIR}"

{
    echo "project: ${PROJECT}"
    echo "samples unified: ${NUM_SAMPLES}"
    echo "samples excluded: ${NUM_EXCLUDED}"
    echo "samples rebuilt from BigWig files: ${NUM_REBUILT}"
    echo "image: $(cat "${MAINDIR}/processed-data/01_setup/01_get_unify_image/recount-unify_${UNIFY_VERSION}.source.txt")"
    echo "job: ${SLURM_JOB_ID} task ${SLURM_ARRAY_TASK_ID} on ${HOSTNAME}"
    echo "date: $(date)"
} > "${OUTDIR}/01_unify_done.txt"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
