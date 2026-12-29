#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=64G
#SBATCH --job-name=04_realign_runs
#SBATCH -c 8
#SBATCH -t 1-00:00:00
#SBATCH -o logs/04_realign_runs.%a.txt
#SBATCH -e logs/04_realign_runs.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-29%10

## Realign with recount-pump (the per-run alignment step of recount3) the
## runs that 02_unify/01_unify.sh left out because their per-run exon sums
## and BigWig files in the backups are both incomplete. One run per array
## task, from processed-data/mouse/06_realign/03_list_runs/runs.tsv (made by
## 03_list_runs.sh).
##
## Same setup as 01_test_pump_controls.sh, which reproduced the 2020 outputs
## of 2 complete runs exactly (see 02_compare_pump_controls.sh): the
## recount-rs5 1.0.2 image and the GRCm38 references at JHPCE, the .sra file
## from SRA's public AWS bucket (the image's prefetch 2.9.1 fails NCBI's TLS
## verification), the reads extracted with the image's parallel-fastq-dump
## with the options of its /download.sh, and given to it as local input.
##
## The outputs go to
## processed-data/mouse/06_realign/04_realign_runs/<loworder>/<project>/<run loworder>/<run>/realigned_att0
## (plus realigned_att0.done), the layout of the backups, named
## <run>!<project>!grcm38!sra.* and with the BigWig files decompressed like
## in the backups, so that 02_unify/01_unify.sh can use them. The logs of
## the download, extraction and recount-pump go next to realigned_att0.

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load Singularity. We use 3.11.4 since the default (4.5.1) needs --userns
## to run images at JHPCE.
module load singularity/3.11.4

## List current modules for reproducibility
module list

MAINDIR=$(git rev-parse --show-toplevel)
## 03_list_runs.sh by default; 08_list_cut_sjout.sh with
## RUNS_FILE=.../08_list_cut_sjout/runs.tsv (and -o to keep the logs apart)
RUNS_FILE="${RUNS_FILE:-${MAINDIR}/processed-data/mouse/06_realign/03_list_runs/runs.tsv}"
read -r STUDY RUN < <(awk -F'\t' -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i + 1 { print $1 "\t" $2 }' "${RUNS_FILE}")
if [[ -z "${RUN}" ]]; then
    echo "No run for task ${SLURM_ARRAY_TASK_ID} in ${RUNS_FILE}"
    exit 1
fi
echo "Run: ${RUN} (${STUDY})"

SIF=/dcs04/hansen/data/recount3/refs/recount-rs5_1.0.2.sif
## Contains grcm38/{star_idx,salmon_index,unmapped_hisat2_idx,gtf,fasta}
REFS=/dcs04/hansen/data/recount3/monorail-external
echo "Image: ${SIF}"
echo "Image md5: $(md5sum "${SIF}" | cut -d ' ' -f 1)"

RUNDIR="${MAINDIR}/processed-data/mouse/06_realign/04_realign_runs/${STUDY: -2}/${STUDY}/${RUN: -2}/${RUN}"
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

## Download the .sra file and extract the reads as /download.sh does
FQDIR="${SCRATCH}/temp/${RUN}_att0/input"
## Reference sequences for .sra files that store alignments (see
## 07_get_refseq.sh): fastq-dump finds them in its working directory
REFSEQ="${MAINDIR}/processed-data/mouse/06_realign/07_get_refseq/refseq"
if [[ -d "${REFSEQ}" ]]; then
    mkdir -p "${FQDIR}"
    cp "${REFSEQ}"/* "${FQDIR}/"
    echo "Copied $(ls "${REFSEQ}" | wc -l) reference sequences from ${REFSEQ}"
fi
mkdir -p "${SCRATCH}/sra"
## SRA_DIR: a folder with the .sra file, when it was downloaded before
if [[ -n "${SRA_DIR}" ]]; then
    cp "${SRA_DIR}/${RUN}.sra" "${SCRATCH}/sra/"
else
    curl -sSfL --retry 5 -o "${SCRATCH}/sra/${RUN}.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/${RUN}/${RUN}"
fi
echo "Downloaded ${RUN}.sra: $(stat -c %s "${SCRATCH}/sra/${RUN}.sra") bytes, md5 $(md5sum < "${SCRATCH}/sra/${RUN}.sra" | cut -d ' ' -f 1)"
singularity exec -B "${SCRATCH}" --pwd "${FQDIR}" "${SIF}" /bin/bash -c "source activate recount && \
    parallel-fastq-dump --sra-id ${SCRATCH}/sra/${RUN}.sra --threads ${SLURM_CPUS_PER_TASK} --tmpdir ${SCRATCH}/sra -L info --split-3 --skip-technical --outdir ." \
    > "${RUNDIR}/fastq_dump.log" 2>&1
cd "${FQDIR}"
if [[ -d "${REFSEQ}" ]]; then
    for f in "${REFSEQ}"/*; do rm "${FQDIR}/$(basename "${f}")"; done
fi
test -f ${RUN}_2.fastq || \
    (test -f ${RUN}_1.fastq && mv ${RUN}_1.fastq ${RUN}_0.fastq) || \
    (test -f ${RUN}.fastq && mv ${RUN}.fastq ${RUN}_0.fastq)
test -f ${RUN}_2.fastq && test -f ${RUN}.fastq && mv ${RUN}.fastq ${RUN}_0.fastq
cd "${SCRATCH}"
ls -l "${FQDIR}"

## Local input: mate 1 (or the single-end reads) first, then mate 2, then the
## unpaired reads, as /download.sh reads them (url1, url2, url0)
C=/container-mounts/recount/temp/input
if [[ -f "${FQDIR}/${RUN}_2.fastq" ]]; then
    files="${C}/${RUN}_1.fastq;${C}/${RUN}_2.fastq"
    [[ -f "${FQDIR}/${RUN}_0.fastq" ]] && files="${files};${C}/${RUN}_0.fastq"
else
    files="${C}/${RUN}_0.fastq"
fi
echo -n "${RUN},${STUDY},grcm38,local,${files}" > "input/${RUN}_att0/accession.txt"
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

## Keep the outputs (and the download and Snakemake logs if it failed),
## named like the 2020 ones, with the BigWig files decompressed as in the
## backups
rsync -a "${SCRATCH}/output/${RUN}_att0/" "${OUTDIR}/"
for f in "${OUTDIR}/${RUN}!${STUDY}!grcm38!local".*; do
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
