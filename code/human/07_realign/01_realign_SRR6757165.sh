#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=64G
#SBATCH --job-name=01_realign_SRR6757165
#SBATCH -c 8
#SBATCH -t 0-12:00:00
#SBATCH -o logs/01_realign_SRR6757165.txt
#SBATCH -e logs/01_realign_SRR6757165.txt
#SBATCH --mail-type=ALL

## Phase 2 of human_plan.md, fix 3: the STAR junction file (sjout) of
## SRR6757165 (SRP133209) in the backups is cut off in chr7, so its
## published junctions miss chr8 to chrM (code/human/02_junctions/02_cut_sjout_sample.R).
## This realigns it with recount-pump (the per-run alignment step of
## recount3), as code/mouse/06_realign/04_realign_runs.sh did for the mouse
## runs: the recount-rs5 1.0.2 image (SRR6757165 was aligned on 2019-12-31,
## before image 1.0.3, with STAR 2.7.3a) and the hg38 references of
## recount-pump at JHPCE.
##
## The reads are the 2 FASTQ files of ENA (916 MB, the same 11,532,866 read
## pairs that the 2020 download extracted from the .sra file), checked with
## their ENA md5 sums and given to the image as local input, mate 1 first.
##
## The outputs go to
## processed-data/human/07_realign/01_realign_SRR6757165/realigned_att0 (not
## in git), named <run>!<project>!hg38!sra.* like the 2020 ones, with the
## BigWig files decompressed as in the backups. The logs of recount-pump go
## next to realigned_att0. 02_check_realigned.R compares the outputs with the
## 2020 ones.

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
RUN=SRR6757165
STUDY=SRP133209
## Plain http: https to ftp.sra.ebi.ac.uk was refused at times on 2026-12-21;
## the md5 sums check the files
ENA=http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR675/005/SRR6757165
MD5_1=ed435e5a2abffba9ace807672b91c810
MD5_2=86a1cdfc832049c4d1067fdd13e4bd81

SIF=/dcs04/hansen/data/recount3/refs/recount-rs5_1.0.2.sif
## Contains hg38/{star_idx,salmon_index,unmapped_hisat2_idx,gtf,fasta}
REFS=/dcs04/hansen/data/recount3/monorail-external
echo "Image: ${SIF}"
echo "Image md5: $(md5sum "${SIF}" | cut -d ' ' -f 1)"

RUNDIR="${MAINDIR}/processed-data/human/07_realign/01_realign_SRR6757165"
OUTDIR="${RUNDIR}/realigned_att0"
if [[ -f "${RUNDIR}/realigned_att0.done" ]]; then
    echo "Already done: ${RUNDIR}/realigned_att0.done exists"
    exit 0
fi
rm -rf "${OUTDIR}"
mkdir -p "${OUTDIR}"

## Work on the node's local disk, as the 2020 runner did in its working
## directory (input/, output/ and temp/ subdirectories)
SCRATCH=$(mktemp -d "/tmp/${USER}_pump_${RUN}_XXXXXX")
cleanup() {
    rm -rf "${SCRATCH}"
}
trap cleanup EXIT
cd "${SCRATCH}"
export RECOUNT_JOB_ID=${RUN}_in0_att0
mkdir -p "input/${RUN}_att0" "output/${RUN}_att0" "temp/${RUN}_att0/input"

## Download the 2 FASTQ files from ENA and check their md5 sums
FQDIR="${SCRATCH}/temp/${RUN}_att0/input"
for m in 1 2; do
    ## ENA closes some transfers partway, so resume them (up to 10 tries)
    for try in $(seq 1 10); do
        if curl -sSfL --retry 5 --retry-connrefused -C - -o "${FQDIR}/${RUN}_${m}.fastq.gz" "${ENA}/${RUN}_${m}.fastq.gz"; then
            break
        fi
        echo "Try ${try} of ${RUN}_${m}.fastq.gz stopped at $(stat -c %s "${FQDIR}/${RUN}_${m}.fastq.gz") bytes"
        [[ ${try} -lt 10 ]] || exit 1
        sleep 30
    done
    md5=$(md5sum < "${FQDIR}/${RUN}_${m}.fastq.gz" | cut -d ' ' -f 1)
    expected=MD5_${m}
    echo "Downloaded ${RUN}_${m}.fastq.gz: $(stat -c %s "${FQDIR}/${RUN}_${m}.fastq.gz") bytes, md5 ${md5}"
    [[ "${md5}" == "${!expected}" ]] || { echo "md5 differs from ENA's ${!expected}"; exit 1; }
    gzip -d "${FQDIR}/${RUN}_${m}.fastq.gz"
done
echo "Reads: $(($(wc -l < "${FQDIR}/${RUN}_1.fastq") / 4)) and $(($(wc -l < "${FQDIR}/${RUN}_2.fastq") / 4))"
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
