#!/bin/bash

###############################################################################
# Script: step_2_trim_merge_collapse.sh
# Purpose: Trim adapters, merge paired-end reads, and collapse identical reads
# Author: Kevin Roy
# Date: 2024-04-29
###############################################################################

#-----------------------------#
# Set directory paths         #
#-----------------------------#
SCRIPTS_DIR="/oak/stanford/groups/larsms/Users/kevinroy/scripts_and_keyfiles/general_scripts"
RAW_DIR="/oak/stanford/groups/larsms/Users/kevinroy/raw_data/by_project/Richard_HYMAN/20221102_virus_probes"
PROCESSED_DIR="/oak/stanford/groups/larsms/Users/kevinroy/processed_data/Richard_HYMAN/20221102_virus_probes"

# Input and output directories
FASTQ_DIR="${RAW_DIR}/all_reads_fastq"
TRIMMED_READS_DIR="${PROCESSED_DIR}/trimmed_fastq"
MERGED_READS_DIR="${PROCESSED_DIR}/merged_fastq"
COLLAPSED_READS_DIR="${PROCESSED_DIR}/collapsed_fastq"

#-----------------------------#
# Create output directories   #
#-----------------------------#
mkdir -p "$TRIMMED_READS_DIR" "$MERGED_READS_DIR" "$COLLAPSED_READS_DIR"

#-----------------------------#
# Change to FASTQ directory   #
#-----------------------------#
cd "$FASTQ_DIR" || { echo "ERROR: FASTQ_DIR not found: $FASTQ_DIR"; exit 1; }

OVERWRITE="true"  # Set to "true" to overwrite output files

#-----------------------------#
# Process each sample         #
#-----------------------------#
for sample in *_R1.fastq.gz; do
    prefix="${sample%_R1.fastq.gz}"  # Extract sample prefix (everything before _R1.fastq.gz)

    echo "Processing sample: $prefix"

    #-----------------------------#
    # Step 1: Adapter trimming    #
    #-----------------------------#
    # Remove TruSeq adapters and trim for quality using bbduk.sh
    bbduk.sh \
        in1="${FASTQ_DIR}/${prefix}_R1.fastq.gz" \
        in2="${FASTQ_DIR}/${prefix}_R2.fastq.gz" \
        out1="${TRIMMED_READS_DIR}/${prefix}_trimmed_R1.fastq.gz" \
        out2="${TRIMMED_READS_DIR}/${prefix}_trimmed_R2.fastq.gz" \
        literal=AGATCGGAAGAGC \
        overwrite="$OVERWRITE" \
        ktrim=r k=13 mink=11 hdist=1 tpe tbo

    #-----------------------------#
    # Step 2: Merge paired reads  #
    #-----------------------------#
    # Merge overlapping paired-end reads using bbmerge.sh
    bbmerge.sh \
        in1="${TRIMMED_READS_DIR}/${prefix}_trimmed_R1.fastq.gz" \
        in2="${TRIMMED_READS_DIR}/${prefix}_trimmed_R2.fastq.gz" \
        out="${MERGED_READS_DIR}/${prefix}_trimmed_merged.fastq" \
        overwrite="$OVERWRITE"

    #-----------------------------#
    # Step 3: Collapse reads      #
    #-----------------------------#
    # Collapse identical merged reads, keeping only those with count >= 2
    python3 "${SCRIPTS_DIR}/collapse_identical_merged_reads_min_counts.py" \
        "${MERGED_READS_DIR}/${prefix}_trimmed_merged.fastq" \
        "${COLLAPSED_READS_DIR}/${prefix}_collapsed.fastq" \
        2

    echo "Finished sample: $prefix"
    echo "----------------------------------------"
done

echo "All samples processed."
