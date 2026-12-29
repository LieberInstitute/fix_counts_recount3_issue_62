#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=24G
#SBATCH --job-name=15_other_attempts
#SBATCH -c 32
#SBATCH -t 0-06:00:00
#SBATCH -o logs/15_other_attempts.txt
#SBATCH -e logs/15_other_attempts.txt

## See 15_other_attempts.py. Usage: sbatch 15_other_attempts.sh

set -e
date
python3 15_other_attempts.py
date
