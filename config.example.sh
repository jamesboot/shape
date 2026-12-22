# Settings for the tRNA SHAPE pipeline.
# Copy this file to config.sh in your project folder, fill it in, and submit the scripts from there.

# This analysis: every output folder is made in here
PROJDIR=/path/to/project

# This repo
REPODIR=/path/to/shape

# Reference tRNAs: FASTA files here, and the bowtie2 index goes in 02_bowtie2_index/.
# Can be shared between projects
REFDIR=/path/to/reference
FASTA_ALA=${REFDIR}/tRNA_Ala_AGC_2_1.fa
FASTA_PRO=${REFDIR}/tRNA_Pro_TGG_3_5.fa

# Raw FASTQ files, for merge_lanes.sh
FASTQDIR=/path/to/fastq

# Two sequencing runs to join, for concat_reads.sh. Same samples, in the same order
RUN1_SHEET=${PROJDIR}/samplesheet_run1.csv
RUN2_SHEET=${PROJDIR}/samplesheet_run2.csv

# Samplesheets made by 01_samplesheet.sh: sample,R1,R2 with no header
READS_SHEET=${PROJDIR}/concat_reads/samplesheet_concat.csv   # for 02_preprocess_reads.sh
DEDUP_SHEET=${PROJDIR}/samplesheet.csv                       # for umidedup.sh

# Sample names, tRNA (Ala, Pro or Pro_Dic) and reagent (DMS, 5NIA or DMSO)
META=${PROJDIR}/meta.csv

# Software
RNAFRAMEWORK_IMG=/path/to/rnaframework.img   # Singularity image with the rf-* tools
SAMTOOLS=/path/to/bin/samtools               # made available inside the image
RSCRIPT_DIR=/path/to/r-environment           # folder holding the Rscript launcher, for shapeplotr.sh
