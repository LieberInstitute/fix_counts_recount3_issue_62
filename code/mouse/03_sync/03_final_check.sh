#!/bin/bash

## Final check of the mouse results, after 02_release_manifest.sh:
## * every project of projects_all.txt (and the 2 pilot controls) has its
##   comparisons, with all 6 gene and exon files and every recount3 sample
## * each project was synced after its last unify (02_unify/01_unify.sh)
## * written files by type and annotation (only M023 should change), and
##   samples added or changed
## * the junction files: the projects of 05_junctions (samples added) and of
##   06_realign/08_list_cut_sjout.sh (samples replaced)
## * the realigned runs (06_realign) used by the unify of their projects
## Writes processed-data/mouse/03_sync/03_final_check/final_check.txt
##
## Usage: bash 03_final_check.sh (on a compute node)

set -e

MAINDIR=$(git rev-parse --show-toplevel)
P="${MAINDIR}/processed-data/mouse"
C="${P}/03_sync/01_sync_to_recount3/comparisons"
LISTS="${P}/02_unify/00_make_project_lists"
OUTDIR="${P}/03_sync/03_final_check"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d)
trap 'rm -rf "${TMP}"' EXIT

{
echo "Final check of the mouse results, $(date)"
echo

## Projects
awk -F'\t' 'NR > 1 && $4 ~ /^control/ { print $1 }' "${LISTS}/projects_pilot_info.tsv" > "${TMP}/controls.txt"
sort -u "${LISTS}/projects_all.txt" "${TMP}/controls.txt" > "${TMP}/expected.txt"
find "${C}" -mindepth 2 -maxdepth 2 -type d -printf '%f\n' | sort > "${TMP}/found.txt"
echo "Projects: $(wc -l < "${LISTS}/projects_all.txt") with wrong counts + $(wc -l < "${TMP}/controls.txt") pilot controls = $(wc -l < "${TMP}/expected.txt")"
echo "Comparison directories: $(wc -l < "${TMP}/found.txt")"
echo "Missing: $(comm -23 "${TMP}/expected.txt" "${TMP}/found.txt" | tr '\n' ' ')"
echo "Unexpected: $(comm -13 "${TMP}/expected.txt" "${TMP}/found.txt" | tr '\n' ' ')"
echo

## Each project: its files, its samples, and synced after its last unify
n_bad=0
: > "${TMP}/summaries.tsv"
: > "${TMP}/release.tsv"
while read -r p; do
    lo=${p: -2}
    d="${C}/${lo}/${p}"
    for f in release_files.tsv comparison_summary.tsv; do
        if [[ ! -s "${d}/${f}" ]]; then
            echo "BAD ${p}: no ${f}"
            n_bad=$((n_bad + 1))
            continue 2
        fi
    done
    n_rows=$(tail -n +2 "${d}/release_files.tsv" | wc -l)
    if [[ "${n_rows}" -ne 6 ]]; then
        echo "BAD ${p}: ${n_rows} gene and exon files"
        n_bad=$((n_bad + 1))
    fi
    done_file="${P}/02_unify/01_unify/${lo}/${p}/01_unify_done.txt"
    if [[ ! -e "${done_file}" ]]; then
        echo "BAD ${p}: no 01_unify_done.txt"
        n_bad=$((n_bad + 1))
    elif [[ "${done_file}" -nt "${d}/release_files.tsv" ]]; then
        echo "BAD ${p}: unified again after its sync"
        n_bad=$((n_bad + 1))
    fi
    tail -n +2 "${d}/comparison_summary.tsv" >> "${TMP}/summaries.tsv"
    tail -n +2 "${d}/release_files.tsv" >> "${TMP}/release.tsv"
done < "${TMP}/expected.txt"
echo "Projects with problems: ${n_bad}"
echo

## Summary columns: project, type, annotation, n_samples, n_samples_added,
## all_metadata_samples_present, n_samples_changed, ...
echo "Files where not all recount3 samples are present: $(awk -F'\t' '$6 != "TRUE"' "${TMP}/summaries.tsv" | wc -l) of $(wc -l < "${TMP}/summaries.tsv")"
echo
echo "Gene and exon files (type, annotation, written, files, samples added, samples changed):"
awk -F'\t' '{ k = $2 "\t" $3 "\t" $5; n[k]++; a[k] += $7; c[k] += $8 } END { for (k in n) print k "\t" n[k] "\t" a[k] "\t" c[k] }' "${TMP}/release.tsv" | sort
echo
echo "Projects with samples added: $(awk -F'\t' '$7 > 0 { print $1 }' "${TMP}/release.tsv" | sort -u | wc -l), samples added: $(awk -F'\t' '$2 == "gene" && $3 == "M023" { s += $7 } END { print s }' "${TMP}/release.tsv")"
echo

## Junction files
echo "Junction files (project, samples, added, changed, written):"
find "${C}" -name release_files_junctions.tsv | sort | while read -r f; do
    awk -F'\t' 'NR == 2 { print $1 "\t" $6 "\t" $7 "\t" $8 "\t" $5 }' "${f}"
done | tee "${TMP}/jx.tsv"
echo "Projects with junction files: $(wc -l < "${TMP}/jx.tsv")"
jx_expected=$(sort -u "${P}/05_junctions/00_make_project_list/projects_junctions.txt" <(tail -n +2 "${P}/06_realign/08_list_cut_sjout/runs.tsv" | cut -f1) | wc -l)
echo "Expected (05_junctions/00_make_project_list + 08_list_cut_sjout): ${jx_expected}"
echo "Expected but missing: $(sort -u "${P}/05_junctions/00_make_project_list/projects_junctions.txt" <(tail -n +2 "${P}/06_realign/08_list_cut_sjout/runs.tsv" | cut -f1) | comm -23 - <(cut -f1 "${TMP}/jx.tsv" | sort) | tr '\n' ' ')"
echo "Replaced samples:"
find "${C}" -name junctions_replaced_samples.tsv | sort | xargs -I{} tail -n +2 {} | cut -f1-3,5,7
echo

## Realigned runs: each run of 03_list_runs.sh in realigned_runs.tsv of its
## project's unify, and each run of 08_list_cut_sjout.sh in that of its
## project's junction unify
echo "Realigned runs not used by their unify:"
n_missing=0
for list in "${P}/06_realign/03_list_runs/runs.tsv:02_unify/01_unify" "${P}/06_realign/08_list_cut_sjout/runs.tsv:05_junctions/01_unify_junctions"; do
    f=${list%%:*}
    u=${list#*:}
    while IFS=$'\t' read -r project run reason; do
        lo=${project: -2}
        r="${P}/${u}/${lo}/${project}/realigned_runs.tsv"
        r_only="${P}/${u}/${lo}/${project}_only_${run}/realigned_runs.tsv"
        if ! grep -qw "${run}" "${r}" 2> /dev/null && ! grep -qw "${run}" "${r_only}" 2> /dev/null; then
            echo "  ${project} ${run} (${u})"
            n_missing=$((n_missing + 1))
        fi
    done < <(tail -n +2 "${f}")
done
echo "  ${n_missing}"
} | tee "${OUTDIR}/final_check.txt"
