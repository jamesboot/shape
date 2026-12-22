#!/usr/bin/env bash

#SBATCH --job-name=bowtie2_index
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --partition=ncpu
#SBATCH --time='72:00:00'
#SBATCH --mem=32G

# Script to build bowtie2 index for the tRNA genome

# Modules
ml purge
ml Bowtie2/2.5.1-GCC-12.3.0

# Directories
# Load settings: see config.example.sh
CONFIG=${CONFIG:-./config.sh}
source "${CONFIG}" || exit 1
: "${REFDIR:?Set REFDIR in config.sh}"
: "${FASTA_ALA:?Set FASTA_ALA in config.sh}"
: "${FASTA_PRO:?Set FASTA_PRO in config.sh}"
INDEXDIR=${REFDIR}/02_bowtie2_index
INPUT1=${FASTA_ALA}
INPUT2=${FASTA_PRO}

# Make directories
mkdir -p ${INDEXDIR}

# Create bowtie2 index1
bowtie2-build \
        --threads ${SLURM_CPUS_PER_TASK} \
        -f \
        ${INPUT1} \
        ${INDEXDIR}/tRNA_Ala_index

# Create bowtie2 index2
bowtie2-build \
        --threads ${SLURM_CPUS_PER_TASK} \
        -f \
        ${INPUT2} \
        ${INDEXDIR}/tRNA_Pro_index