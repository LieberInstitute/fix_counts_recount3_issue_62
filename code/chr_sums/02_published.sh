#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=02_published
#SBATCH -c 2
#SBATCH -t 1-00:00:00
#SBATCH --array=1-100%40
#SBATCH -o logs/02_published.%x.%a.txt
#SBATCH -e logs/02_published.%x.%a.txt

## Sums by chromosome of every sample in the files of a list of 01_list_files.sh
## (chr_sums.c). Files on S3 are streamed: only the sums and the rows of chrY are
## saved.
##
## Writes, in processed-data/chr_sums/02_published/<set> (not in git), for each
## file, <organism>.<source>.<type>.<project>.tsv (source, project, sample, sums
## of each group of <organism>.groups.tsv) and .chrY.gz (the rows of chrY).
## A file is only written when the whole input was read and has the expected
## rows; files that exist are not read again, so it can be resubmitted.
##
## Usage: sbatch -J <set> 02_published.sh <set>

set -e -o pipefail

echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"

SET=$1
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/chr_sums"
OUTDIR="${D}/02_published/${SET}"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "${OUTDIR}/tmp.${SLURM_ARRAY_TASK_ID}.XXXXXX")
gcc -O2 -o "${TMP}/chr_sums" chr_sums.c

get() { if [[ "$1" == https://* ]]; then curl -sSf --retry 5 --retry-delay 5 --speed-limit 1000 --speed-time 120 "$1"; else cat "$1"; fi; }
failed=0
done_n=0
while IFS=$'\t' read -r organism source project type where; do
    name="${organism}.${source}.${type}.${project}"
    [[ -e "${OUTDIR}/${name}.tsv" ]] && continue
    n_groups=$(($(wc -l < "${D}/00_rows/${organism}.groups.tsv") - 1))
    ok=0
    for i in 1 2 3; do
        if get "${where}" < /dev/null | gzip -dc |
            "${TMP}/chr_sums" published "${D}/00_rows/${organism}.${type}.tsv" "${n_groups}" "${TMP}/kept" > "${TMP}/sums"; then
            ok=1
            break
        fi
        echo "Try ${i} failed: ${name}"
        [[ "${where}" == https://* ]] || break
        sleep 20
    done
    if [[ "${ok}" == 0 ]]; then
        echo "FAILED: ${name}"
        failed=$((failed + 1))
        continue
    fi
    gzip -c "${TMP}/kept" > "${TMP}/kept.gz"
    mv "${TMP}/kept.gz" "${OUTDIR}/${name}.chrY.gz"
    awk -v OFS='\t' -v s="${source}" -v p="${project}" '{ print s, p, $0 }' "${TMP}/sums" > "${TMP}/named"
    mv "${TMP}/named" "${OUTDIR}/${name}.tsv"
    done_n=$((done_n + 1))
done < <(awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${SLURM_ARRAY_TASK_MAX}" 'NR % n == t % n' "${D}/01_list_files/${SET}.tsv")
find "${TMP}" -delete
echo "${done_n} files done, ${failed} failed"

echo "**** Job ends ****"
date
