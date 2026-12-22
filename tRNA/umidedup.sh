#!/usr/bin/env bash

#SBATCH --job-name=umitools_dedup
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --partition=ncpu
#SBATCH --time='6:00:00'
#SBATCH --mem=32G
#SBATCH --array=1-27

# This script performs UMI deduplication on BAM files 

# Load modules
ml purge
ml Anaconda3/2020.07

# Directories
# Load settings: see config.example.sh
CONFIG=${CONFIG:-./config.sh}
source "${CONFIG}" || exit 1
: "${PROJDIR:?Set PROJDIR in config.sh}"
: "${DEDUP_SHEET:?Set DEDUP_SHEET in config.sh}"
# Which alignments to deduplicate: Ala or Pro. For Ala, submit with --export=ALL,TRNA=Ala
TRNA=${TRNA:-Pro}
DESIGN=${DEDUP_SHEET}
# Do not edit
THREADS=${SLURM_CPUS_PER_TASK}
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${DESIGN} | cut -d ',' -f 1)
ALIGNDIR=${PROJDIR}/02_bowtie2_outs/tRNA_${TRNA}_index
UMIDIR=${PROJDIR}/06_umi_dedup_${TRNA}

# Make dir
mkdir -p ${UMIDIR}

# Extract UMI as the first 10bp of R1.  
# Move extracted sequence to headers and hard-clip the sequence.
echo Starting UMI dedup...
source activate umi_tools_1.1.4
umi_tools dedup \
  --stdin=${ALIGNDIR}/${SAMPLE}_sorted.bam \
  --log=${UMIDIR}/${SAMPLE}.umi_log > ${UMIDIR}/${SAMPLE}_dedup.bam
conda deactivate
echo Finished UMI dedup...
echo "----------------------------------------"