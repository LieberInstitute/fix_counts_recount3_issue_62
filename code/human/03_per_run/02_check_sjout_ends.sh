#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=02_check_sjout_ends
#SBATCH -c 1
#SBATCH -t 0-12:00:00
#SBATCH -o logs/02_check_sjout_ends.%a.txt
#SBATCH -e logs/02_check_sjout_ends.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-50%25

## A STAR junction file (sjout) cut at a line boundary has no malformed line,
## so 01_scan_runs.sh cannot see it. As in code/mouse/05_junctions/03_check_sjout_ends.sh:
## sjout files list the junctions in the chromosome order of the STAR index
## (hg38 chrName.txt: chr1 to chr22, chrX, chrY, chrM, then 269 unplaced
## contigs and spike-ins), and most end in the last contigs. For each
## non-empty sjout file that ends earlier (in chr1 to chrM), this compares it
## with the bamcount_jx file of the same run, which bamcount wrote from the
## BAM file independently of STAR: one line per read alignment with
## junctions. A file is cut short if bamcount saw many reads with junctions
## in the chromosomes after its last one; STAR's filters can drop a few,
## mostly in unplaced contigs, so the reads in later main chromosomes (chr1
## to chrM) are counted apart.
##
## Results: processed-data/human/03_per_run/02_check_sjout_ends/sjout_ends.<task>.tsv
## with, for each file, its last chromosome, the bamcount_jx reads with
## junctions (all, in later chromosomes, and in later main chromosomes), and
## the chromosome where most of the later ones are. It reads every runs.*.tsv
## file of 01_scan_runs.sh, including runs.multi_attempt.tsv.
##
## With SOURCE=gtex (or tcga), it reads 01_scan_runs_gtex and writes to
## 02_check_sjout_ends_gtex (or _tcga). Usage for GTEx:
## sbatch -o logs/02_check_sjout_ends_gtex.%a.txt -e logs/02_check_sjout_ends_gtex.%a.txt \
##     --export=ALL,SOURCE=gtex 02_check_sjout_ends.sh

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
SOURCE="${SOURCE:-sra}"
echo "Source: ${SOURCE}"
if [[ "${SOURCE}" == "gtex" || "${SOURCE}" == "tcga" ]]; then
    SCAN="${MAINDIR}/processed-data/human/03_per_run/01_scan_runs_${SOURCE}"
    OUTDIR="${MAINDIR}/processed-data/human/03_per_run/02_check_sjout_ends_${SOURCE}"
else
    SCAN="${MAINDIR}/processed-data/human/03_per_run/01_scan_runs"
    OUTDIR="${MAINDIR}/processed-data/human/03_per_run/02_check_sjout_ends"
fi
CHRNAMES=$(readlink -f "${MAINDIR}/raw-data/recount3")/monorail-external/hg38/star_idx/chrName.txt
N_MAIN=25
mkdir -p "${OUTDIR}"
N_TASKS=50
out="${OUTDIR}/sjout_ends.${SLURM_ARRAY_TASK_ID}.tsv"
echo -e "project\trun\tbackup_dir\tattempt\tlast_chromosome\tsjout_lines\tbamcount_jx_reads\tbamcount_jx_reads_after\tbamcount_jx_reads_after_main\tchromosome_most_after" > "${out}"

## Non-empty files that end in chr1 to chrM
awk -F'\t' -v n="${N_MAIN}" 'NR == FNR { if (FNR <= n) early[$1] = 1; next }
    FNR > 1 && $16 != "NA" && $16 > 0 && ($21 in early) { print $1 "\t" $2 "\t" $5 "\t" $7 "\t" $21 "\t" $16 }' \
    "${CHRNAMES}" "${SCAN}"/runs.*.tsv |
    sort | awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' |
    while IFS=$'\t' read -r project run d attempt last n_lines; do
        if [[ "${d}" == */gtexv8/* ]]; then
            jx="${d}/${attempt}/$(basename "${d}")!gtexv8!hg38!rsync.bamcount_jx.tsv.zst"
        elif [[ "${d}" == */ga/tcga/* ]]; then
            jx="${d}/${attempt}/${run}!tcga!hg38!gdc.bamcount_jx.tsv.zst"
        elif [[ "${d}" == */gtexv6/* ]]; then
            jx="${d}/${attempt}/${run}!SRP012682!hg38!sra.bamcount_jx.tsv.zst"
        else
            jx="${d}/${attempt}/${run}!${project}!hg38!sra.bamcount_jx.tsv.zst"
        fi
        if [[ ! -e "${jx}" ]]; then
            echo -e "${project}\t${run}\t${d}\t${attempt}\t${last}\t${n_lines}\tno bamcount_jx file\t\t\t" >> "${out}"
            continue
        fi
        stats=$(zstd -dc "${jx}" 2> /dev/null |
            awk -F'\t' -v last="${last}" -v names="${CHRNAMES}" -v nmain="${N_MAIN}" '
                BEGIN { while ((getline cn < names) > 0) pos[cn] = ++k }
                { n++ }
                ($1 in pos) && pos[$1] > pos[last] { after++; c[$1]++; if (pos[$1] <= nmain) main++ }
                END { for (x in c) if (c[x] > m) { m = c[x]; top = x }; printf "%d\t%d\t%d\t%s", n, after, main, (top == "" ? "NA" : top) }')
        echo -e "${project}\t${run}\t${d}\t${attempt}\t${last}\t${n_lines}\t${stats}" >> "${out}"
    done
echo "Files checked: $(($(wc -l < "${out}") - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
