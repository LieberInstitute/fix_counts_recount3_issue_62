#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=04_star_splices
#SBATCH -c 1
#SBATCH -t 0-06:00:00
#SBATCH -o logs/04_star_splices.txt
#SBATCH -e logs/04_star_splices.txt
#SBATCH --mail-type=ALL

## A second test for the STAR junction files (sjout) that 02_check_sjout_ends.sh
## finds may be cut short (they end in chr1 to chrX and bamcount saw more than
## 100 reads with junctions in later chromosomes from chr1 to chrM, the rule
## used for mouse). In human, that rule also catches samples with few or
## targeted junctions, whose sjout files end early because STAR filtered out
## the junctions of the later chromosomes. STAR's own log
## (*.align.log, "Number of splices: Total") counts the splices of the uniquely
## mapped reads, before the filters of the sjout file. So the sum of column 7
## of the sjout file (uniquely mapped reads per junction) divided by that
## number is the share of splices kept, which depends on the sample type, and
## is far lower than in the other runs of the project in a cut file.
##
## For each project with a file flagged by 02_check_sjout_ends.sh, this
## computes that ratio for every run of the project with a non-empty sjout
## file in 01_scan_runs.sh.
##
## Results: processed-data/human/03_per_run/04_star_splices/ratios.tsv
## (project, run, backup_dir, attempt, last_chromosome, sjout_lines,
## sjout_unique_reads, star_splices_total, ratio)
##
## Usage: sbatch 04_star_splices.sh (for GTEx, with SOURCE=gtex, which reads
## 01_scan_runs_gtex and 02_check_sjout_ends_gtex and writes to
## 04_star_splices_gtex, and likewise for TCGA with tcga:
## sbatch -o logs/04_star_splices_gtex.txt -e logs/04_star_splices_gtex.txt \
##     --export=ALL,SOURCE=gtex 04_star_splices.sh)

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
SOURCE="${SOURCE:-sra}"
echo "Source: ${SOURCE}"
[[ "${SOURCE}" == "sra" ]] && sfx="" || sfx="_${SOURCE}"
SCAN="${MAINDIR}/processed-data/human/03_per_run/01_scan_runs${sfx}"
ENDS="${MAINDIR}/processed-data/human/03_per_run/02_check_sjout_ends${sfx}"
OUTDIR="${MAINDIR}/processed-data/human/03_per_run/04_star_splices${sfx}"
CHRNAMES=$(readlink -f "${MAINDIR}/raw-data/recount3")/monorail-external/hg38/star_idx/chrName.txt
mkdir -p "${OUTDIR}"
out="${OUTDIR}/ratios.tsv"

## Projects with a file flagged by the mouse rule
projects=$(awk -F'\t' 'NR == FNR { if (FNR <= 23) early[$1] = 1; next }
    FNR > 1 && ($5 in early) && $9 != "" && $9 > 100 { print $1 }' "${CHRNAMES}" "${ENDS}"/sjout_ends.*.tsv | sort -u)
echo "Projects: $(echo ${projects})"

echo -e "project\trun\tbackup_dir\tattempt\tlast_chromosome\tsjout_lines\tsjout_unique_reads\tstar_splices_total\tratio" > "${out}"
awk -F'\t' -v p="${projects}" 'BEGIN { n = split(p, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
    FNR > 1 && ($1 in keep) && $15 == "ok" && $16 > 0 { print $1 "\t" $2 "\t" $5 "\t" $7 "\t" $21 "\t" $16 }' \
    "${SCAN}"/runs.*.tsv | sort |
    while IFS=$'\t' read -r project run d attempt last n_lines; do
        if [[ "${d}" == */gtexv8/* ]]; then
            prefix="${d}/${attempt}/$(basename "${d}")!gtexv8!hg38!rsync"
        elif [[ "${d}" == */ga/tcga/* ]]; then
            prefix="${d}/${attempt}/${run}!tcga!hg38!gdc"
        elif [[ "${d}" == */gtexv6/* ]]; then
            prefix="${d}/${attempt}/${run}!SRP012682!hg38!sra"
        else
            prefix="${d}/${attempt}/${run}!${project}!hg38!sra"
        fi
        unique=$(zstd -dc "${prefix}.sjout.zst" | awk -F'\t' '{ s += $7 } END { print s + 0 }')
        splices=$(grep -m 1 "Number of splices: Total" "${prefix}.align.log" | awk -F'|' '{ gsub(/[ \t]/, "", $2); print $2 }')
        awk -v x="${project}\t${run}\t${d}\t${attempt}\t${last}\t${n_lines}" -v u="${unique}" -v t="${splices:-NA}" \
            'BEGIN { printf "%s\t%s\t%s\t%s\n", x, u, t, (t > 0 ? sprintf("%.4f", u / t) : "NA") }' >> "${out}"
    done
echo "Runs: $(($(wc -l < "${out}") - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
