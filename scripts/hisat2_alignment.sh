#!/bin/bash

# RNA-seq alignment pipeline
# Arabidopsis TAIR10 + HISAT2 + samtools

set -e

THREADS=4

INDEX="reference/hisat2_index/TAIR10"
INPUT_DIR="raw_data"
OUTPUT_DIR="alignment"

mkdir -p ${OUTPUT_DIR}

SAMPLES=(
SRR7779219
SRR7779220
SRR7779221
SRR7779225
SRR7779226
SRR7779227
)

for SAMPLE in "${SAMPLES[@]}"
do

echo "Starting alignment for ${SAMPLE}"

hisat2 \
-p ${THREADS} \
-x ${INDEX} \
-U ${INPUT_DIR}/${SAMPLE}.fastq.gz \
| samtools sort \
-@ ${THREADS} \
-o ${OUTPUT_DIR}/${SAMPLE}.sorted.bam

echo "Indexing BAM for ${SAMPLE}"

samtools index \
${OUTPUT_DIR}/${SAMPLE}.sorted.bam

echo "Finished ${SAMPLE}"

done

echo "All samples completed successfully!"
