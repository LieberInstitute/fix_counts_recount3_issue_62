#!/bin/bash
## DRAFT, to edit before using it: copies the files of the release from S3 to the IDIES
## copy of recount3. Run it after upload_to_s3.sh, on a computer that can write to the IDIES
## folder. S3 is public, so it needs no AWS credentials: only bash, awk, curl and md5sum, and
## manifest.tsv.gz (from the release folder) next to this script.
##
##   1. Edit DEST: the folder with human/ and mouse/, which is
##      https://data.idies.jhu.edu/recount3/data on the web.
##   2. bash s3_to_idies.sh list    # what would be copied, to idies.files.tsv
##   3. bash s3_to_idies.sh copy    # copies it
##   4. python3 verify_upload.py <DEST>    # compares IDIES with the manifest
##
## IDIES has fewer projects than S3, so it only copies:
## * the corrected files that IDIES already has
## * the new files of the projects that IDIES already has, and the new annotations
## With ALL=1, it copies all the files.
##
## Each file is downloaded to <file>.part, compared with the md5 sum of the manifest, and only
## then takes the place of the old one. It never deletes other files. If it stops, run it
## again: the files that are right are not downloaded again.

set -e -o pipefail
DEST=${DEST:-/EDIT/THIS/recount3/data}
JOBS=${JOBS:-8}
ALL=${ALL:-0}
export DEST SOURCE=${SOURCE:-https://recount-opendata.s3.amazonaws.com/recount3/release}
STEP=$1
cd "$(dirname "$0")"
[[ -d ${DEST}/human && -d ${DEST}/mouse ]] || { echo "DEST (${DEST}) has to have the folders human and mouse"; exit 1; }
[[ -s manifest.tsv.gz ]] || { echo "manifest.tsv.gz is missing"; exit 1; }

list() { # path, bytes and md5 of the files to copy
    gzip -dc manifest.tsv.gz | tail -n +2 | awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, $7, $8 }' | while IFS=$'\t' read -r path action change bytes md5; do
        if [[ ${ALL} != 1 ]]; then
            ## It has 28 projects that IDIES does not have: use the one in idies_mouse_list/
            if [[ ${path} == mouse/data_sources/sra/metadata/sra.recount_project.MD.gz ]]; then
                continue
            fi
            if [[ ${action} == replace ]]; then
                [[ -e ${DEST}/${path} ]] || continue
            elif [[ ${change} != new_annotations ]]; then
                [[ -d ${DEST}/${path%/*} ]] || continue
            fi
        fi
        printf '%s\t%s\t%s\n' "${path}" "${bytes}" "${md5}"
    done
}

copy() {
    local path=$1 bytes=$2 md5=$3 to="${DEST}/$1" i
    ## Already right?
    if [[ -e ${to} && $(wc -c < "${to}") -eq ${bytes} && $(md5sum < "${to}" | cut -c1-32) == "${md5}" ]]; then
        echo "same ${path}"
        return 0
    fi
    mkdir -p "$(dirname "${to}")"
    for i in 1 2 3; do
        if curl -sSf --retry 3 -o "${to}.part" "${SOURCE}/${path}" && [[ $(md5sum < "${to}.part" | cut -c1-32) == "${md5}" ]]; then
            mv "${to}.part" "${to}"
            echo "copied ${path}"
            return 0
        fi
        sleep $((i * 5))
    done
    rm -f "${to}.part"
    echo "FAILED ${path}"
}
export -f copy

case "${STEP}" in
    list)
        list > idies.files.tsv
        awk -F'\t' '{ n++; b += $2 } END { printf "%d files to copy, %.1f GB: see idies.files.tsv\n", n, b / 1e9 }' idies.files.tsv
        ;;
    copy)
        [[ -e idies.files.tsv ]] || { echo "Run the step list first"; exit 1; }
        tr '\t' '\n' < idies.files.tsv | xargs -n 3 -P "${JOBS}" bash -c 'copy "$@"' _ > idies.log.txt
        cut -d ' ' -f 1 idies.log.txt | sort | uniq -c
        ! grep '^FAILED' idies.log.txt
        ;;
    *)
        echo "Usage: s3_to_idies.sh list or copy"
        exit 1
        ;;
esac
