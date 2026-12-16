#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=64G
#SBATCH --job-name=01_test_pump_controls
#SBATCH -c 8
#SBATCH -t 0-04:00:00
#SBATCH -o logs/01_test_pump_controls.%a.txt
#SBATCH -e logs/01_test_pump_controls.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-2

## Test whether recount-pump (the per-run alignment step of recount3) run
## today reproduces the 2020 outputs, before using it to realign the 29 runs
## whose per-run files in the backups are incomplete. Each task realigns one
## complete run whose 2020 outputs are intact in the backups:
##   1: SRR6691420 (SRP132493, single-end, 3 MB in SRA)
##   2: SRR6340820 (SRP126053, paired-end, 8 MB in SRA)
## with the recount-rs5 1.0.2 image (the mouse runs were aligned on
## 2020-02-20 and 21, before image 1.0.3 of 2020-02-24) and the GRCm38
## references used by recount-pump, both already at JHPCE in
## /dcs04/hansen/data/recount3.
##
## The image's own download (prefetch 2.9.1 over https) no longer works: it
## cannot verify NCBI's current TLS certificate. So the .sra file is
## downloaded with curl from SRA's public AWS bucket, and the reads are
## extracted inside the image with its own parallel-fastq-dump, with the
## same options and file renaming as its /download.sh. The FASTQ files are
## then given to the image as local input (up to 3 files: mates 1 and 2, and
## the unpaired reads that --split-3 writes for some paired runs). Local input
## names the outputs <run>!<study>!grcm38!local.*, so they are renamed to
## <run>!<study>!grcm38!sra.* like the 2020 outputs. The outputs go to
## processed-data/mouse/06_realign/01_test_pump_controls/<run>, and
## 02_compare_pump_controls.sh compares them with the backups.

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
case ${SLURM_ARRAY_TASK_ID} in
    1) RUN=SRR6691420; STUDY=SRP132493 ;;
    2) RUN=SRR6340820; STUDY=SRP126053 ;;
    *) echo "No run for task ${SLURM_ARRAY_TASK_ID}"; exit 1 ;;
esac
echo "Run: ${RUN} (${STUDY})"

SIF=/dcs04/hansen/data/recount3/refs/recount-rs5_1.0.2.sif
## Contains grcm38/{star_idx,salmon_index,unmapped_hisat2_idx,gtf,fasta}
REFS=/dcs04/hansen/data/recount3/monorail-external
echo "Image: ${SIF}"
echo "Image md5: $(md5sum "${SIF}" | cut -d ' ' -f 1)"

OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/01_test_pump_controls/${RUN}"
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
mkdir -p "${SCRATCH}/sra"
curl -sSfL --retry 5 -o "${SCRATCH}/sra/${RUN}.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/${RUN}/${RUN}"
echo "Downloaded ${RUN}.sra: $(stat -c %s "${SCRATCH}/sra/${RUN}.sra") bytes, md5 $(md5sum < "${SCRATCH}/sra/${RUN}.sra" | cut -d ' ' -f 1)"
singularity exec -B "${SCRATCH}" --pwd "${FQDIR}" "${SIF}" /bin/bash -c "source activate recount && \
    parallel-fastq-dump --sra-id ${SCRATCH}/sra/${RUN}.sra --threads ${SLURM_CPUS_PER_TASK} --tmpdir ${SCRATCH}/sra -L info --split-3 --skip-technical --outdir ." \
    > "${OUTDIR}/fastq_dump.log" 2>&1
cd "${FQDIR}"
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
    > "${OUTDIR}/pump.log" 2>&1
status=$?
set -e
echo "recount-pump exit status: ${status}"
tail -n 30 "${OUTDIR}/pump.log"

## Keep the outputs (and the download and Snakemake logs if it failed),
## named like the 2020 ones
rsync -a "${SCRATCH}/output/${RUN}_att0/" "${OUTDIR}/output/"
for f in "${OUTDIR}/output/${RUN}!${STUDY}!grcm38!local".*; do
    [[ -e "${f}" ]] && mv "${f}" "${f/!local./!sra.}"
done
if [[ ${status} -ne 0 ]]; then
    find "${SCRATCH}/temp" -name "*.log" -exec cp {} "${OUTDIR}/" \;
fi
ls -l "${OUTDIR}/output"

echo "**** Job ends ****"
date
exit ${status}

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
