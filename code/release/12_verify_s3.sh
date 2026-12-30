#!/bin/bash
#SBATCH -p katun
#SBATCH -c 4
#SBATCH --mem=6G
#SBATCH -t 4:00:00
#SBATCH --array=1-20
#SBATCH --job-name=12_verify_s3

## Compares every file on S3 with the release, after the upload: the md5 sum, or the
## checksum of the parts for the files uploaded in parts. It is release/verify_upload.py
## with --full, in 20 parts of a similar size, as it reads all the large files. It downloads
## nothing: S3 gives the checksums. It takes about 7 minutes.
##
## Usage, in this folder:
##   srun -p katun --mem=4G bash 12_verify_s3.sh split
##   sbatch -o ../../processed-data/release/07_test_release/tmp/s3_parts/logs/%a.txt 12_verify_s3.sh
## The logs of the 20 parts are together in logs/12_verify_s3.txt

set -e
export R=/dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62
T=$R/processed-data/release/07_test_release/tmp/s3_parts
mkdir -p $T/logs
cd $T

if [ "$1" = split ]; then
    python3 - <<'P'
import csv, gzip, os, shutil
R = os.environ["R"]
with gzip.open(R + "/release/manifest.tsv.gz", "rt", newline="") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    rows, names = list(rd), rd.fieldnames
rows.sort(key=lambda x: -int(x["bytes"]))
for i in range(20):
    d = str(i + 1)
    os.makedirs(d, exist_ok=True)
    if not os.path.lexists(d + "/files"):
        os.symlink(R + "/release/files", d + "/files")
    shutil.copy(R + "/release/verify_upload.py", d)
    with gzip.open(d + "/manifest.tsv.gz", "wt", newline="") as fh:
        w = csv.DictWriter(fh, names, delimiter="\t")
        w.writeheader()
        w.writerows(rows[i::20])
print(len(rows), "files in 20 parts")
P
else
    date
    python3 $SLURM_ARRAY_TASK_ID/verify_upload.py s3 --full
    date
fi
