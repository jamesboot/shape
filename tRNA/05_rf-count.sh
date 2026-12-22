#!/usr/bin/env bash

#SBATCH --job-name=rf-count
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --partition=ncpu
#SBATCH --time='1:00:00'
#SBATCH --mem=32G

# Modules
ml purge
ml SAMtools/1.18-GCC-12.3.0
ml Singularity/3.6.4

# Input parameters
# Load settings: see config.example.sh
CONFIG=${CONFIG:-./config.sh}
source "${CONFIG}" || exit 1
: "${PROJDIR:?Set PROJDIR in config.sh}"
: "${REFDIR:?Set REFDIR in config.sh}"
: "${FASTA_ALA:?Set FASTA_ALA in config.sh}"
: "${FASTA_PRO:?Set FASTA_PRO in config.sh}"
: "${RNAFRAMEWORK_IMG:?Set RNAFRAMEWORK_IMG in config.sh}"
: "${SAMTOOLS:?Set SAMTOOLS in config.sh}"

INPUT1=${PROJDIR}/06_umi_dedup_Ala
INPUT2=${PROJDIR}/06_umi_dedup_Pro

INDEXDIR=${REFDIR}/02_bowtie2_index
INDEX1=${INDEXDIR}/tRNA_Ala_index
FASTA1=${FASTA_ALA}
INDEX2=${INDEXDIR}/tRNA_Pro_index
FASTA2=${FASTA_PRO}

# Run rf-count for tRNA_Ala
OUTDIR1=${PROJDIR}/03_rf-count_Ala_outs
singularity exec \
    -B ${PROJDIR}:${PROJDIR} -B ${INDEXDIR}:${INDEXDIR} -B ${SAMTOOLS}:${SAMTOOLS} ${RNAFRAMEWORK_IMG} \
        rf-count \
        --overwrite \
        --fasta ${FASTA1} \
        --count-mutations \
        --min-quality 20 \
        --eval-surrounding \
        --max-collapse-distance 6 \
        --right-deletion \
        --mutation-map \
        --output-dir ${OUTDIR1} \
        ${INPUT1}/*_dedup.bam

# Run rf-count for tRNA_Pro
OUTDIR2=${PROJDIR}/03_rf-count_Pro_outs
singularity exec \
    -B ${PROJDIR}:${PROJDIR} -B ${INDEXDIR}:${INDEXDIR} -B ${SAMTOOLS}:${SAMTOOLS} ${RNAFRAMEWORK_IMG} \
        rf-count \
        --overwrite \
        --fasta ${FASTA2} \
        --count-mutations \
        --min-quality 20 \
        --eval-surrounding \
        --max-collapse-distance 6 \
        --right-deletion \
        --mutation-map \
        --output-dir ${OUTDIR2} \
        ${INPUT2}/*_dedup.bam