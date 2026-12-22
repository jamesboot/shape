#!/usr/bin/env bash

#SBATCH --job-name=rf-rctools-cov
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=ncpu
#SBATCH --time='00:10:00'
#SBATCH --mem=8G

# Modules
ml purge
ml Singularity/3.6.4

# Input parameters
# Load settings: see config.example.sh
CONFIG=${CONFIG:-./config.sh}
source "${CONFIG}" || exit 1
: "${PROJDIR:?Set PROJDIR in config.sh}"
: "${RNAFRAMEWORK_IMG:?Set RNAFRAMEWORK_IMG in config.sh}"
ITER=("Ala" "Pro")

# Loop through Amino Acids
for AA in ${ITER[@]}
do
    # Define input directory
    INPUT=${PROJDIR}/03_rf-count_${AA}_outs

    # Locate all .rc files in the input directory - using find - save to array
    mapfile -t INFILES < <(find "$INPUT" -type f -name '*.rc')

    # Loop through each XML file
    for RC in "${INFILES[@]}"
    do
        # Get the full directory path from the full path
        OUTPATH=$(dirname "$RC")
        # Extract the file name from the OUTPATH
        FILENAME=$(basename "$RC")
        # Run rf-rctools view
        singularity exec \
            -B ${PROJDIR}:${PROJDIR} ${RNAFRAMEWORK_IMG} \
            rf-rctools view -t \
                ${RC} > ${OUTPATH}/${FILENAME%.rc}_cov.txt
    done
done