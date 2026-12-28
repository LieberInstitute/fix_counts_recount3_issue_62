#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=6G
#SBATCH --job-name=04_md5
#SBATCH -c 4
#SBATCH -t 0-06:00:00
#SBATCH --array=1-45
#SBATCH -o logs/04_md5.%a.txt
#SBATCH -e logs/04_md5.%a.txt

## Reads every file of the release completely: md5 sum, and for the gzip files, that they
## decompress without errors. Each task has a similar number of bytes.
##
## Writes processed-data/release/04_md5/<task>.tsv (not in git): path, bytes, md5, and
## if it decompresses (or is a BigWig file)
##
## Usage: sbatch 04_md5.sh, after 03_build.py

set -e -o pipefail
date
python3 04_md5.py "${SLURM_ARRAY_TASK_ID}" "${SLURM_ARRAY_TASK_COUNT}" "${SLURM_CPUS_PER_TASK}"
date
