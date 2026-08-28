#!/bin/bash

# Alignment QC summary using samtools flagstat

BAM_DIR="alignment"
OUT="qc/alignment/alignment_flagstat_summary.txt"

echo "Alignment QC summary" > ${OUT}
echo "====================" >> ${OUT}
echo "" >> ${OUT}

for BAM in ${BAM_DIR}/*.sorted.bam
do

SAMPLE=$(basename ${BAM} .sorted.bam)

echo "Sample: ${SAMPLE}" >> ${OUT}
echo "----------------" >> ${OUT}

samtools flagstat ${BAM} >> ${OUT}

echo "" >> ${OUT}

done

echo "QC report completed!"
