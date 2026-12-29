#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=17_release_junctions
#SBATCH -c 16
#SBATCH -t 0-02:00:00
#SBATCH -o logs/17_release_junctions.txt
#SBATCH -e logs/17_release_junctions.txt

## See 17_release_junctions.py. Usage: sbatch 17_release_junctions.sh

set -e
date
python3 17_release_junctions.py
date
