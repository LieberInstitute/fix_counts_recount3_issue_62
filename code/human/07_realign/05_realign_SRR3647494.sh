#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=64G
#SBATCH --job-name=05_realign_SRR3647494
#SBATCH -c 8
#SBATCH -t 0-12:00:00
#SBATCH -o logs/05_realign_SRR3647494.txt
#SBATCH -e logs/05_realign_SRR3647494.txt

## The all.bw BigWig file of SRR3647494 (SRP076277) in the backups, and on S3, is
## damaged in chr21, chr22 and chrX (code/chr_sums/14_check_bigwig.sh). This
## realigns the run with recount-pump to make it again, as
## 01_realign_SRR6757165.sh did for another run: the recount-rs5 1.0.2 image
## (with STAR 2.7.3a, the version of the 2019 run) and the hg38 references of
## recount-pump at JHPCE.
##
## The reads are those of the .sra file (05_download_SRR3647494.sh), given to the
## image as local input, mate 1 first.
##
## The outputs go to
## processed-data/human/07_realign/05_realign_SRR3647494/realigned_att0 (not
## in git), named <run>!<project>!hg38!sra.* like the 2019 ones, with the
## BigWig files decompressed as in the backups. The logs of recount-pump go
## next to realigned_att0. 06_check_SRR3647494.sh compares the outputs with the
## 2019 ones.

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"

## Load Singularity. We use 3.11.4 since the default (4.5.1) needs --userns
## to run images at JHPCE.
module load singularity/3.11.4

## List current modules for reproducibility
module list

MAINDIR=$(git rev-parse --show-toplevel)
RUN=SRR3647494
STUDY=SRP076277

SIF=/dcs04/hansen/data/recount3/refs/recount-rs5_1.0.2.sif
## Contains hg38/{star_idx,salmon_index,unmapped_hisat2_idx,gtf,fasta}
REFS=/dcs04/hansen/data/recount3/monorail-external
echo "Image: ${SIF}"
echo "Image md5: $(md5sum "${SIF}" | cut -d ' ' -f 1)"

RUNDIR="${MAINDIR}/processed-data/human/07_realign/05_realign_SRR3647494"
OUTDIR="${RUNDIR}/realigned_att0"
if [[ -f "${RUNDIR}/realigned_att0.done" ]]; then
    echo "Already done: ${RUNDIR}/realigned_att0.done exists"
    exit 0
fi
rm -rf "${OUTDIR}"
mkdir -p "${OUTDIR}"

## Work on the node's local disk, as the 2020 runner did in its working
## directory (input/, output/ and temp/ subdirectories)
df -h /tmp
SCRATCH=$(mktemp -d "/tmp/${USER}_pump_${RUN}_XXXXXX")
cleanup() {
    rm -rf "${SCRATCH}"
}
trap cleanup EXIT
cd "${SCRATCH}"
export RECOUNT_JOB_ID=${RUN}_in0_att0
mkdir -p "input/${RUN}_att0" "output/${RUN}_att0" "temp/${RUN}_att0/input"

## Extract the reads of the .sra file of 05_download_SRR3647494.sh as /download.sh
## does
FQDIR="${SCRATCH}/temp/${RUN}_att0/input"
mkdir -p "${SCRATCH}/sra"
cp "${RUNDIR}/sra/${RUN}.sra" "${SCRATCH}/sra/"
singularity exec -B "${SCRATCH}" --pwd "${FQDIR}" "${SIF}" /bin/bash -c "source activate recount && \
    parallel-fastq-dump --sra-id ${SCRATCH}/sra/${RUN}.sra --threads ${SLURM_CPUS_PER_TASK} --tmpdir ${SCRATCH}/sra -L info --split-3 --skip-technical --outdir ." \
    > "${RUNDIR}/fastq_dump.log" 2>&1
date
## All its 33,227,357 reads have to be pairs
[[ ! -e "${FQDIR}/${RUN}.fastq" ]] || { echo "Some reads have no mate"; ls -l "${FQDIR}"; exit 1; }
echo "Reads: $(($(wc -l < "${FQDIR}/${RUN}_1.fastq") / 4)) and $(($(wc -l < "${FQDIR}/${RUN}_2.fastq") / 4))"
[[ $(wc -l < "${FQDIR}/${RUN}_1.fastq") == $((4 * 33227357)) && $(wc -l < "${FQDIR}/${RUN}_2.fastq") == $((4 * 33227357)) ]] || { echo "Wrong number of reads"; exit 1; }
ls -l "${FQDIR}"

## Local input: mate 1, then mate 2, as /download.sh reads them
C=/container-mounts/recount/temp/input
echo -n "${RUN},${STUDY},hg38,local,${C}/${RUN}_1.fastq;${C}/${RUN}_2.fastq" > "input/${RUN}_att0/accession.txt"
cat "input/${RUN}_att0/accession.txt"; echo

export RECOUNT_INPUT=/container-mounts/recount/input
export RECOUNT_OUTPUT=/container-mounts/recount/output
export RECOUNT_REF=/container-mounts/recount/ref
export RECOUNT_TEMP=/container-mounts/recount/temp
export RECOUNT_CPUS=${SLURM_CPUS_PER_TASK}

set +e
singularity exec \
    -B "${REFS}:${RECOUNT_REF}" \
    -B "${SCRATCH}/temp/${RUN}_att0:${RECOUNT_TEMP}" \
    -B "${SCRATCH}/input/${RUN}_att0:${RECOUNT_INPUT}" \
    -B "${SCRATCH}/output/${RUN}_att0:${RECOUNT_OUTPUT}" \
    "${SIF}" /bin/bash -x -c "source activate recount && /startup.sh && /workflow.bash" \
    > "${RUNDIR}/pump.log" 2>&1
status=$?
set -e
echo "recount-pump exit status: ${status}"
tail -n 30 "${RUNDIR}/pump.log"

## Keep the outputs (and the Snakemake logs if it failed), named like the
## 2020 ones, with the BigWig files decompressed as in the backups
rsync -a "${SCRATCH}/output/${RUN}_att0/" "${OUTDIR}/"
for f in "${OUTDIR}/${RUN}!${STUDY}!hg38!local".*; do
    [[ -e "${f}" ]] && mv "${f}" "${f/!local./!sra.}"
done
if [[ ${status} -ne 0 ]]; then
    find "${SCRATCH}/temp" -name "*.log" -exec cp {} "${RUNDIR}/" \;
else
    for f in "${OUTDIR}"/*.bw.zst; do
        zstd -q -d --rm "${f}"
    done
    touch "${RUNDIR}/realigned_att0.done"
fi
ls -l "${OUTDIR}"

echo "**** Job ends ****"
date
exit ${status}

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
