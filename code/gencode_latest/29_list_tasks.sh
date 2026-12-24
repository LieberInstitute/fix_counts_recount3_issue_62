#!/bin/bash
## gencode_latest_counts_plan.md, phase 3: groups the projects of 15_list_samples.sh
## into tasks for 30_count_all.sh, of about 1 hour with 8 cores each, with the
## times of the pilot: 35 (human) or 18 (mouse) seconds per sample, and 15 or 6 to
## write the files of a project. Larger projects have their own task. The longest
## tasks go first.
##
## Writes processed-data/gencode_latest/29_list_tasks/all.tsv, and test.tsv with
## some projects of the pilot in smaller tasks, to compare with its counts (31_compare_pilot.sh):
## task, organism, source, project, samples.
##
## Usage: bash 29_list_tasks.sh

set -e -o pipefail
D="$(git rev-parse --show-toplevel)/processed-data/gencode_latest"
mkdir -p "${D}/29_list_tasks"
export LC_ALL=C
group() {
    awk -F'\t' -v OFS='\t' '{ print ($1 == "human" ? 35 * $4 + 15 : 18 * $4 + 6), $0 }' |
        sort -t$'\t' -k2,2 -k1,1nr -k4,4 |
        awk -F'\t' -v OFS='\t' -v max="$1" '
            $2 != o || total + $1 > max { t++; total = 0; o = $2 }
            { total += $1; print t, $0 }' |
        awk -F'\t' -v OFS='\t' '{ s[$1] += $2; l[NR] = $0 } END { for (i = 1; i <= NR; i++) { split(l[i], x, "\t"); print s[x[1]], l[i] } }' |
        sort -t$'\t' -k1,1nr -k2,2n -k3,3nr -k6,6 |
        awk -F'\t' -v OFS='\t' 'BEGIN { print "task", "organism", "source", "project", "samples" } $2 != p { t++; p = $2 } { print t, $4, $5, $6, $7 }'
}
group 28800 < "${D}/15_list_samples/projects.tsv" > "${D}/29_list_tasks/all.tsv"
awk -F'\t' -v OFS='\t' 'NR > 1 && ($4 < 90 || $3 == "SRP156769" || $3 == "SRP201139") { print $1, $2, $3, $4 }' "${D}/15_list_samples/pilot.tsv" |
    group 2400 > "${D}/29_list_tasks/test.tsv"
[[ $(tail -n +2 "${D}/29_list_tasks/all.tsv" | cut -f 2-5 | sort | md5sum) == $(sort "${D}/15_list_samples/projects.tsv" | md5sum) ]]
for i in all test; do
    awk -F'\t' -v i="${i}" 'NR > 1 { n++; s += $5; t = $1 } END { print i ": " t " tasks, " n " projects, " s " samples" }' "${D}/29_list_tasks/${i}.tsv"
done
