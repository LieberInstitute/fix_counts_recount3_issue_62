#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=03_check_sjout_ends
#SBATCH -c 1
#SBATCH -t 0-06:00:00
#SBATCH -o logs/03_check_sjout_ends.%a.txt
#SBATCH -e logs/03_check_sjout_ends.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-50

## A STAR junction file (sjout) cut at a line boundary has no malformed line,
## so 02_scan_sjout.sh cannot see it. sjout files list the junctions in the
## chromosome order of the STAR index (chrName.txt: chr1 to chr19, chrX,
## chrY, chrM, then the unplaced contigs and the spike-ins), and most end
## in the last contigs. For each sjout file that ends earlier (in chr1 to
## chrM), this compares it with the bamcount_jx file of the same run,
## which bamcount wrote from the BAM file independently of STAR: one line
## per read alignment with junctions. A file is cut short if bamcount saw
## many reads with junctions in the chromosomes after the last one of the
## sjout file (a few reads can be filtered out by STAR's own filters).
##
## Many sjout files end in chrX or chrY although bamcount saw a few thousand
## reads with junctions in JH584304.1 (an unplaced contig at the end of
## chrName.txt), out of millions: STAR's filters can drop such junctions,
## and cuts at random points would not end exactly at a chromosome boundary.
## So the reads in later main chromosomes (chr1 to chrM) are counted apart.
##
## Results: processed-data/mouse/05_junctions/03_check_sjout_ends/sjout_ends.<task>.tsv
## with, for each file, its last chromosome, the bamcount_jx reads with
## junctions in later chromosomes (all, and in chr1 to chrM only), and the
## chromosome where most of them are.

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
SCAN="${MAINDIR}/processed-data/mouse/05_junctions/02_scan_sjout"
OUTDIR="${MAINDIR}/processed-data/mouse/05_junctions/03_check_sjout_ends"
CHRNAMES=/dcs04/hansen/data/recount3/monorail-external/grcm38/star_idx/chrName.txt
mkdir -p "${OUTDIR}"
N_TASKS=50

out="${OUTDIR}/sjout_ends.${SLURM_ARRAY_TASK_ID}.tsv"
echo -e "project\trun\tattempt_dir\tlast_chromosome\tn_lines\tbamcount_jx_reads\tbamcount_jx_reads_after\tbamcount_jx_reads_after_chr1_to_chrM\tmain_chromosome_after" > "${out}"

## Files that end in chr1 to chrM (positions 1 to 22 in chrName.txt)
awk -F'\t' 'NR == FNR { if (FNR <= 22) early[$1] = 1; next }
    FNR > 1 && ($10 in early) { print $1 "\t" $2 "\t" $3 "\t" $10 "\t" $5 }' "${CHRNAMES}" "${SCAN}"/sjout_scan.*.tsv |
    sort | awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' |
    while IFS=$'\t' read -r project run d last n_lines; do
        study=$(basename "$(dirname "$(dirname "$(dirname "${d}")")")")
        jx="${d}/${run}!${study}!grcm38!sra.bamcount_jx.tsv.zst"
        if [[ ! -e "${jx}" ]]; then
            echo -e "${project}\t${run}\t${d}\t${last}\t${n_lines}\tno bamcount_jx file\t\t\t" >> "${out}"
            continue
        fi
        stats=$(zstd -dc "$(readlink -f "${jx}")" 2> /dev/null |
            awk -F'\t' -v last="${last}" -v names="${CHRNAMES}" '
                BEGIN { while ((getline cn < names) > 0) pos[cn] = ++k }
                { n++ }
                ($1 in pos) && pos[$1] > pos[last] { after++; c[$1]++; if (pos[$1] <= 22) main++ }
                END { for (x in c) if (c[x] > m) { m = c[x]; top = x }; printf "%d\t%d\t%d\t%s", n, after, main, top }')
        echo -e "${project}\t${run}\t${d}\t${last}\t${n_lines}\t${stats}" >> "${out}"
    done
echo "Files checked: $(($(wc -l < "${out}") - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
