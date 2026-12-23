#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=64G
#SBATCH --job-name=26_realign
#SBATCH -c 8
#SBATCH -t 0-12:00:00
#SBATCH --exclude=compute-168
#SBATCH -o logs/26_realign.%a.txt
#SBATCH -e logs/26_realign.%a.txt

## Realigns a run of 24_list_damaged.sh (the array task is its row), whose BigWig
## file is damaged, with recount-pump, from the .sra file of 25_download_sra.sh. As
## code/mouse/06_realign/04_realign_runs.sh and
## code/human/07_realign/05_realign_SRR3647494.sh: the recount-rs5 1.0.2 image, with
## the STAR version of the original run (2.7.3a), and the hg38 or grcm38 references.
##
## Writes processed-data/gencode_latest/26_realign/<organism>/<project>/<run>:
## realigned_att0 (not in git), with the files named as in the backups, and the logs.
## 27_check_realigned.sh compares them with the original ones.
##
## Usage: sbatch --array=<rows> 26_realign.sh

set -e
echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
IFS=$'\t' read -r ORGANISM STUDY RUN OLD BYTES < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "${D}/24_list_damaged/runs.tsv")
[[ -n "${RUN}" ]] || { echo "No run in this row"; exit 1; }
if [[ "${ORGANISM}" == human ]]; then GENOME=hg38; else GENOME=grcm38; fi
echo "Run: ${RUN} (${STUDY}, ${GENOME})"
grep -q "STAR version=2.7.3a" "${OLD}/${RUN}!${STUDY}!${GENOME}!sra.align.log" || { echo "Another STAR version"; exit 1; }

SIF=/dcs04/hansen/data/recount3/refs/recount-rs5_1.0.2.sif
## Contains {hg38,grcm38}/{star_idx,salmon_index,unmapped_hisat2_idx,gtf,fasta}
REFS=/dcs04/hansen/data/recount3/monorail-external
echo "Image: ${SIF}"
echo "Image md5: $(md5sum "${SIF}" | cut -d ' ' -f 1)"

RUNDIR="${D}/26_realign/${ORGANISM}/${STUDY}/${RUN}"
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

## Extract the reads of the .sra file as /download.sh does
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
cp "${D}/25_download_sra/${RUN}.sra" "${SCRATCH}/sra/"
[[ $(stat -c %s "${SCRATCH}/sra/${RUN}.sra") == "${BYTES}" ]]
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

## The original run aligned the same number of reads (or pairs)
n_old=$(awk -F'\t' '/Number of input reads/ { print $2; exit }' "${OLD}/${RUN}!${STUDY}!${GENOME}!sra.align.log")
if [[ -f "${FQDIR}/${RUN}_2.fastq" ]]; then n_new=$(($(wc -l < "${FQDIR}/${RUN}_1.fastq") / 4)); else n_new=$(($(wc -l < "${FQDIR}/${RUN}_0.fastq") / 4)); fi
echo "Reads: ${n_new}, and ${n_old} in the original run"
[[ "${n_new}" == "${n_old}" ]] || { echo "Different number of reads"; exit 1; }

## Local input: mate 1 (or the single-end reads) first, then mate 2, then the
## unpaired reads, as /download.sh reads them (url1, url2, url0)
C=/container-mounts/recount/temp/input
if [[ -f "${FQDIR}/${RUN}_2.fastq" ]]; then
    files="${C}/${RUN}_1.fastq;${C}/${RUN}_2.fastq"
    [[ -f "${FQDIR}/${RUN}_0.fastq" ]] && files="${files};${C}/${RUN}_0.fastq"
else
    files="${C}/${RUN}_0.fastq"
fi
echo -n "${RUN},${STUDY},${GENOME},local,${files}" > "input/${RUN}_att0/accession.txt"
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
for f in "${OUTDIR}/${RUN}!${STUDY}!${GENOME}!local".*; do
    [[ -e "${f}" ]] && mv "${f}" "${f/!local./!sra.}"
done
if [[ ${status} -ne 0 ]]; then
    find "${SCRATCH}/temp" -name "*.log" -exec cp {} "${RUNDIR}/" \;
else
    for f in "${OUTDIR}"/*.bw.zst; do
        zstd -q -d --rm "${f}"
    done
    touch "${RUNDIR}/realigned_att0.done"
    find "${D}/25_download_sra/${RUN}.sra" -delete
fi
ls -l "${OUTDIR}"

echo "**** Job ends ****"
date
exit ${status}

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
