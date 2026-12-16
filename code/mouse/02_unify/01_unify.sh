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
##   N=$(wc -l < ../../../processed-data/mouse/02_unify/00_make_project_lists/projects_all.txt)
##   sbatch --array=1-${N}%1 --export=ALL,PROJECTS_FILE=projects_all.txt 01_unify.sh
##
## With REALIGNED=1, runs realigned by ../06_realign/04_realign_runs.sh (the
## runs whose exon sums and BigWig files in the backups are both incomplete)
## use their realigned files instead of the backups. They are listed in
## realigned_runs.tsv.
##
## ONLY_RUNS (runs separated by commas) unifies only those runs of the
## project, into <output directory>_only_<runs>. It is used to remake the
## junctions of one sample of a project too large to remake whole (see
## ../05_junctions/04_patch_junctions.sh).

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
## A file name in processed-data/mouse/02_unify/00_make_project_lists, or a full path
PROJECTS_FILE="${PROJECTS_FILE:-projects_test.txt}"
if [[ "${PROJECTS_FILE}" != /* ]]; then
    PROJECTS_FILE="${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists/${PROJECTS_FILE}"
fi
PROJECT=$(awk -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i' "${PROJECTS_FILE}")
if [[ -z "${PROJECT}" ]]; then
    echo "No project for task ${SLURM_ARRAY_TASK_ID} in ${PROJECTS_FILE}"
    exit 1
fi
LO=${PROJECT: -2}
echo "Project: ${PROJECT}"

OUTDIR="${MAINDIR}/processed-data/mouse/02_unify/01_unify/${LO}/${PROJECT}"
## WITH_JUNCTIONS=1 also runs the unifier's junction step, and writes
## everything to processed-data/mouse/05_junctions/01_unify_junctions instead
if [[ -n "${WITH_JUNCTIONS}" ]]; then
    OUTDIR="${MAINDIR}/processed-data/mouse/05_junctions/01_unify_junctions/${LO}/${PROJECT}"
fi
if [[ -n "${ONLY_RUNS}" ]]; then
    OUTDIR="${OUTDIR}_only_${ONLY_RUNS//,/_}"
fi
if [[ -f "${OUTDIR}/01_unify_done.txt" ]]; then
    echo "Already done: ${OUTDIR}/01_unify_done.txt exists"
    exit 0
fi

## Inputs from 01_setup
UNIFY_VERSION="1.1.1"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_${UNIFY_VERSION}.sif"
RUNNER="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/run_recount_unify.sh"
REFS="${MAINDIR}/processed-data/mouse/01_setup/02_get_unify_refs"
## Resolve the raw-data soft link: the container needs the real path
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
RECOUNT3_URL="http://duffel.rail.bio/recount3/mouse/data_sources/sra"
REALIGNED_DIR="$(readlink -f "${MAINDIR}/processed-data/mouse/06_realign/04_realign_runs")"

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
if [[ -n "${ONLY_RUNS}" ]]; then
    awk -F'\t' -v runs="${ONLY_RUNS}" 'BEGIN { n = split(runs, r, ","); for (i = 1; i <= n; i++) keep[r[i]] = 1 }
        $2 in keep' "${SCRATCH}/samples_recount3.tsv" > "${SCRATCH}/samples_only.tsv"
    if [[ $(wc -l < "${SCRATCH}/samples_only.tsv") -ne $(tr ',' '\n' <<< "${ONLY_RUNS}" | wc -l) ]]; then
        echo "Some of ${ONLY_RUNS} are not in the recount3 metadata of ${PROJECT}"
        exit 1
    fi
    mv "${SCRATCH}/samples_only.tsv" "${SCRATCH}/samples_recount3.tsv"
fi
echo "Samples in recount3: $(wc -l < "${SCRATCH}/samples_recount3.tsv")"

## Find the recount-pump outputs for each run: one backup directory with
## exactly one finished attempt. The runs of 2 projects (SRP067005 and
## SRP151005) are backed up in 2 tranches (sra_mouse_v1_4 and sra_mouse_v1_5).
## A run with several backup directories is used only if its exon sums files
## (all and unique) and its bamcount_auc.tsv file are identical in all of
## them, and then the first one is used. They are listed in
## duplicate_backups.tsv.
## Fingerprint of the files of a run that the unifier uses for the counts
run_files_md5() {
    local p="$1/$2!$3!grcm38!sra"
    {
        zstd -dc "${p}.all.exon_bw_count.zst" 2> /dev/null | md5sum
        zstd -dc "${p}.unique.exon_bw_count.zst" 2> /dev/null | md5sum
        md5sum < "${p}.bamcount_auc.tsv" 2> /dev/null || echo "no bamcount_auc.tsv"
    } | md5sum | cut -d ' ' -f 1
}
shopt -s nullglob
echo -e "run\treason" > "${SCRATCH}/excluded_runs.tsv"
echo -e "run\tbackup_directories\tused" > "${SCRATCH}/duplicate_backups.tsv"
echo -e "run\trealigned_directory" > "${SCRATCH}/realigned_runs.tsv"
: > "${SCRATCH}/candidates.tsv"
while IFS=$'\t' read -r study run; do
    rlo=${run: -2}
    realigned="${REALIGNED_DIR}/${LO}/${study}/${rlo}/${run}/realigned_att0"
    if [[ -n "${REALIGNED}" && -f "${realigned}.done" ]]; then
        echo -e "${run}\t${realigned}" >> "${SCRATCH}/realigned_runs.tsv"
        echo -e "${study}\t${run}\t${realigned}" >> "${SCRATCH}/candidates.tsv"
        continue
    fi
    rundirs=("${BACKUPS}"/sra_mouse_v1_*/"${LO}/${study}/${rlo}/${run}")
    if [[ ${#rundirs[@]} -eq 0 ]]; then
        echo -e "${run}\t0 backup directories" >> "${SCRATCH}/excluded_runs.tsv"
        continue
    fi
    attempt_dirs=()
    for rundir in "${rundirs[@]}"; do
        attempts=("${rundir}"/*_att*.done)
        if [[ ${#attempts[@]} -eq 1 ]]; then
            attempt_dirs+=("${rundir}/$(basename "${attempts[0]}" .done)")
        fi
    done
    if [[ ${#attempt_dirs[@]} -ne ${#rundirs[@]} ]]; then
        echo -e "${run}\tnot exactly 1 finished attempt in each of its ${#rundirs[@]} backup directories" >> "${SCRATCH}/excluded_runs.tsv"
        continue
    fi
    if [[ ${#attempt_dirs[@]} -gt 1 ]]; then
        n_md5=$(for d in "${attempt_dirs[@]}"; do run_files_md5 "${d}" "${run}" "${study}"; done | sort -u | wc -l)
        if [[ ${n_md5} -ne 1 ]]; then
            echo -e "${run}\t${#rundirs[@]} backup directories with different files" >> "${SCRATCH}/excluded_runs.tsv"
            continue
        fi
        echo -e "${run}\t$(IFS=,; echo "${attempt_dirs[*]}")\t${attempt_dirs[0]}" >> "${SCRATCH}/duplicate_backups.tsv"
    fi
    echo -e "${study}\t${run}\t${attempt_dirs[0]}" >> "${SCRATCH}/candidates.tsv"
done < "${SCRATCH}/samples_recount3.tsv"
shopt -u nullglob
if [[ $(wc -l < "${SCRATCH}/duplicate_backups.tsv") -gt 1 ]]; then
    echo "Runs with several backup directories with identical files:"
    cat "${SCRATCH}/duplicate_backups.tsv"
fi
NUM_REALIGNED=$(($(wc -l < "${SCRATCH}/realigned_runs.tsv") - 1))
echo "Samples using realigned files: ${NUM_REALIGNED}"
cat "${SCRATCH}/realigned_runs.tsv"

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
## of this project exactly, before trusting it for the incomplete ones. Only
## needed if some runs have to be rebuilt: BigWig files store the coverage as
## 32-bit floats, which hold whole numbers exactly only up to 16,777,216, so
## exons with a higher coverage per base cannot be reproduced exactly (for
## example 1 of the 710,078 exons of ERR590405 in ERP006823, with a sum of
## 2,000,495,442 over 142 bases, differs by 1).
N_BIGWIG_CONTROLS=${N_BIGWIG_CONTROLS:-2}
echo -e "run\ttype\trows\tidentical_to_original" > "${SCRATCH}/bigwig_controls.tsv"
complete_runs=$(awk -F'\t' -v n="${NUM_EXONS}" '$2 == n { k = split($1, p, "/"); split(p[k], q, "!"); c[q[1]]++ }
    END { for (r in c) if (c[r] == 2) print r }' "${SCRATCH}/exon_file_checks.tsv" | sort)
n_complete=$(echo "${complete_runs}" | grep -c . || true)
n_candidates=$(wc -l < "${SCRATCH}/candidates.tsv")
if [[ ${n_complete} -eq ${n_candidates} ]]; then
    echo "All ${n_candidates} runs have complete exon sums files: no BigWig controls needed"
    N_BIGWIG_CONTROLS=0
fi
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
    ## The unifier keeps one attempt directory per study and directory name
    ## without its trailing attempt number (sra_mouse_v1_31_in67177_att for
    ## sra_mouse_v1_31_in67177_att3), so each realigned run (realigned_att0)
    ## gets a name of its own
    attempt_name=$(basename "${attempt_dir}")
    if [[ "${attempt_dir}" == "${REALIGNED_DIR}/"* ]]; then
        attempt_name="realigned_${run}_att0"
    fi
    linkdir="${WORKDIR}/input_from_pump/${LO}/${study}/${rlo}/${run}/${attempt_name}"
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

## With WITH_JUNCTIONS=1, check every STAR junction file (sjout): 9 tab
## separated fields per line, with numbers in all but the first. The sjout
## file of SRR6378535 (SRP126833) is truncated in chr1, and its last line is
## the first 6 fields of a record followed by the whole record:
##   chr1 133294088 133294562 1 1 0 chr1 133294088 133294562 1 1 0 27 0 63
## The 2020 unifier read 133294088 as its count; unifier 1.1.1 stops on it.
## Such lines (15 fields, where fields 1-6 equal fields 7-12) are replaced by
## their last 9 fields, in a copy of the file, and listed in
## repaired_sjout.tsv. Any other malformed line stops the job.
echo -e "run\tline\toriginal\trepaired" > "${SCRATCH}/repaired_sjout.tsv"
if [[ -n "${WITH_JUNCTIONS}" ]]; then
    while IFS=$'\t' read -r study run; do
        rlo=${run: -2}
        sj=$(find "${WORKDIR}/input_from_pump/${LO}/${study}/${rlo}/${run}" -name "${run}!${study}!grcm38!sra.sjout.zst")
        [[ -n "${sj}" ]] || continue
        set +e
        ## zstd ignores symbolic links, so give it the file they point to
        zstd -dc "$(readlink -f "${sj}")" | awk -F'\t' -v run="${run}" -v logf="${SCRATCH}/repaired_sjout.tsv" -v out="${SCRATCH}/sjout_repaired" '
            function numeric(from, to,   i) { for (i = from; i <= to; i++) if ($i !~ /^[0-9]+$/) return 0; return 1 }
            NF == 9 && numeric(2, 9) { print > out; next }
            NF == 15 && numeric(2, 6) && numeric(8, 15) && $1 == $7 && $2 == $8 && $3 == $9 && $4 == $10 && $5 == $11 && $6 == $12 {
                fixed = $7; for (i = 8; i <= 15; i++) fixed = fixed "\t" $i
                print fixed > out
                gsub(/\t/, " ", fixed); line = $0; gsub(/\t/, " ", line)
                print run "\t" NR "\t" line "\t" fixed >> logf
                n++; next
            }
            { print "Malformed sjout line " NR " of " run ": " $0 > "/dev/stderr"; bad = 1; exit 1 }
            END { if (bad) exit 1; exit (n > 0 ? 2 : 0) }'
        status=("${PIPESTATUS[@]}")
        set -e
        if [[ ${status[0]} -ne 0 ]]; then
            echo "Stopping: could not decompress the sjout file of ${run}"
            exit 1
        elif [[ ${status[1]} -eq 2 ]]; then
            ## Replace the link with the repaired copy
            rm "${sj}"
            zstd -q -o "${sj}" "${SCRATCH}/sjout_repaired"
            echo "Repaired the sjout file of ${run}"
        elif [[ ${status[1]} -ne 0 ]]; then
            echo "Stopping: the sjout file of ${run} has lines that cannot be repaired"
            exit 1
        fi
        rm -f "${SCRATCH}/sjout_repaired"
    done < <(tail -n +2 "${SCRATCH}/manifest.tsv")
    cat "${SCRATCH}/repaired_sjout.tsv"
fi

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
if [[ -z "${WITH_JUNCTIONS}" ]]; then
    export SKIP_JUNCTIONS=1
fi
export SINGULARITY_BIND="${BACKUPS}"
if [[ ${NUM_REALIGNED} -gt 0 ]]; then
    SINGULARITY_BIND="${SINGULARITY_BIND},${REALIGNED_DIR}"
fi
export APPTAINER_BIND="${SINGULARITY_BIND}"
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

## Keep the junction files and logs, even if a later step failed
if [[ -n "${WITH_JUNCTIONS}" ]]; then
    mkdir -p "${OUTDIR}/junctions"
    for d in "${WORKDIR}" "${WORKDIR}/run_files"; do
        if [[ -d "${d}/junction_counts_per_study/${LO}/${PROJECT}" ]]; then
            rsync -rlt "${d}/junction_counts_per_study/${LO}/${PROJECT}/" "${OUTDIR}/junctions/"
        fi
        for f in ids.tsv recount-unify.output.jxs.txt samples.tsv; do
            [[ -f "${d}/${f}" ]] && cp "${d}/${f}" "${OUTDIR}/junctions/"
        done
    done
    ls -lh "${OUTDIR}/junctions"
fi

## The unifier's last check (check_against_megadepth_resum.sh) compares the
## total gene counts of some samples with the total coverage of their BigWig
## files. BigWig files store the coverage as 32-bit floats, which hold whole
## numbers exactly only up to 16,777,216, so samples with exons with a higher
## coverage per base fail it by a tiny amount (for example ERR590405 in
## ERP006823: 24,688,544,192 against 24,688,544,191), while their counts,
## computed from the BAM files, are right. If the unifier stopped only there,
## after its checks of the gene and exon sums files passed, we compare the
## exon sums file used for each failed sample with megadepth's sums over its
## BigWig file, row by row. We accept the run only if every row that differs
## has a sum above 16,777,216 and differs by less than float32 rounding allows
## (a relative difference below 2^-23). A truncated or shifted file would
## fail this. The differences are listed in float_rounding_rows.tsv.
echo -e "run\trow\texon_sums_file\tbigwig" > "${SCRATCH}/float_rounding_rows.tsv"
BIGWIG_CHECK="passed"
## The runner moves the unifier files to run_files/ only after it succeeds
RUN_FILES="${WORKDIR}/run_files"
if ! grep -q "^SUCCESS$" "${SCRATCH}/run_recount_unify.log"; then
    RUN_FILES="${WORKDIR}"
    [[ -f "${WORKDIR}/run_files/auc_resum_check.run" ]] && RUN_FILES="${WORKDIR}/run_files"
    bad_runs=""
    if [[ -f "${RUN_FILES}/auc_resum_check.run" ]]; then
        bad_runs=$(awk '$1 == "BAD_COUNT" { print $2 }' "${RUN_FILES}/auc_resum_check.run" | sort -u)
    fi
    n_sums_checks=$(cat "${RUN_FILES}/gene_checks.tsv" "${RUN_FILES}/exon_checks.tsv" 2> /dev/null |
        grep -c "NUM_ROWS_COLUMNS_AND_NO_BLANKS_CHECKS_PASSED" || true)
    echo "Unifier checks in ${RUN_FILES}: ${n_sums_checks} of 6 sums checks passed; BigWig check failed for: $(echo ${bad_runs})"
    if [[ -z "${bad_runs}" || ${n_sums_checks} -ne 6 ]]; then
        echo "The unifier did not finish"
        exit 1
    fi
    for run in ${bad_runs}; do
        read -r study attempt_dir < <(awk -F'\t' -v r="${run}" '$2 == r { print $1 "\t" $3 }' "${SCRATCH}/candidates.tsv")
        prefix="${run}!${study}!grcm38!sra"
        ## The file the unifier used: a link to the original, or a rebuilt copy
        ## (zstd ignores links, so resolve them)
        used=$(find "${WORKDIR}/input_from_pump" -name "${prefix}.all.exon_bw_count.zst" | head -n 1)
        [[ -n "${used}" ]] && used=$(readlink -f "${used}")
        out="${SCRATCH}/float_check/${run}"
        mkdir -p "${out}"
        if [[ -z "${used}" ]] || ! "${MEGADEPTH[@]}" "${attempt_dir}/${prefix}.all.bw" --annotation "${EXONS_BED}" --op sum \
            --no-annotation-stdout --prefix "${out}/all" > "${out}/all.megadepth.log" 2>&1 ||
            ! cut -f 1-3 "${out}/all.annotation.tsv" | cmp -s - "${EXONS_BED}"; then
            echo "The unifier's BigWig check failed for ${run}, and megadepth could not re-check it"
            exit 1
        fi
        if ! paste <(zstd -dc "${used}" | cut -f 4) <(cut -f 4 "${out}/all.annotation.tsv") |
            awk -F'\t' -v run="${run}" 'BEGIN { OFS = "\t" }
                { o = $1 + 0; n = $2 + 0 }
                o != n { d++; if (o <= 16777216 || n - o > o * 1.1920929e-07 || o - n > o * 1.1920929e-07) bad++; print run, NR, o, n }
                END { exit (bad > 0 || d == 0) }' >> "${SCRATCH}/float_rounding_rows.tsv"; then
            echo "The unifier's BigWig check failed for ${run}, and float rounding does not explain it"
            exit 1
        fi
        echo "The unifier's BigWig check failed for ${run} only because of float rounding in its BigWig file"
    done
    BIGWIG_CHECK="differences explained by float rounding in the BigWig files of: $(echo ${bad_runs})"
    cat "${SCRATCH}/float_rounding_rows.tsv"
fi

## Copy the results: the per-study gene and exon sums, the sample ids, and
## the unifier logs and checks (without the large intermediate files)
mkdir -p "${OUTDIR}"
cp "${SCRATCH}"/{samples_recount3.tsv,manifest.tsv,excluded_runs.tsv,exon_file_checks.tsv,rebuilt_runs.tsv,bigwig_controls.tsv,float_rounding_rows.tsv,duplicate_backups.tsv,realigned_runs.tsv,repaired_sjout.tsv,run_recount_unify.log} "${OUTDIR}/"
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
    "${RUN_FILES}/" "${OUTDIR}/run_files/"
[[ -f "${WORKDIR}/ids.tsv" ]] && cp "${WORKDIR}/ids.tsv" "${OUTDIR}/"
ls -lhR "${OUTDIR}/gene_sums" "${OUTDIR}/exon_sums"
du -sh "${OUTDIR}"

{
    echo "project: ${PROJECT}"
    echo "samples unified: ${NUM_SAMPLES}"
    echo "samples excluded: ${NUM_EXCLUDED}"
    echo "samples rebuilt from BigWig files: ${NUM_REBUILT}"
    echo "samples using realigned files: ${NUM_REALIGNED}"
    echo "unifier BigWig check: ${BIGWIG_CHECK}"
    echo "image: $(cat "${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_${UNIFY_VERSION}.source.txt")"
    echo "job: ${SLURM_JOB_ID} task ${SLURM_ARRAY_TASK_ID} on ${HOSTNAME}"
    echo "date: $(date)"
} > "${OUTDIR}/01_unify_done.txt"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
