#!/bin/bash
# =============================================================================
# Step 1: Quality Control & Adapter Trimming with Trimmomatic
# =============================================================================
# Description:
#   Trims raw paired-end (PE) FASTQ reads by removing adapter sequences and
#   low-quality bases using Trimmomatic. Outputs cleaned paired/unpaired reads.
#
# Input:
#   - Raw FASTQ files (R1 and R2, gzipped)
#   - Adapter file (e.g., TruSeq3-PE.fa, NexteraPE-PE.fa)
# Output:
#   - Cleaned paired FASTQ files: clean_sample_R1.fastq.gz, clean_sample_R2.fastq.gz
#   - Unpaired FASTQ files: unpaired_R1.fastq.gz, unpaired_R2.fastq.gz
#
# Usage:
#   bash 01_quality_control_trimmomatic.sh <R1.fq.gz> <R2.fq.gz> <sample_prefix>
#
# Example:
#   bash 01_quality_control_trimmomatic.sh XRN2-3-3_1.fq.gz XRN2-3-3_2.fq.gz XRN2-3-3
#
# Parameters (adjust as needed):
#   THREADS       : number of CPU threads (default: 8)
#   ADAPTER_FILE  : FASTA file containing adapter sequences
#   LEADING/TRAILING: trim bases below quality score 3 at both ends
#   SLIDINGWINDOW : 4bp window, average quality < 15 → truncate
#   MINLEN        : discard reads < 36 bp after trimming
# =============================================================================

set -euo pipefail

if [ $# -lt 3 ]; then
    echo "Usage: $0 <R1.fastq.gz> <R2.fastq.gz> <sample_prefix>"
    exit 1
fi

R1="$1"
R2="$2"
SAMPLE="$3"

THREADS=8
# Auto-detect adapter file from conda environment or use provided path
ADAPTER_FILE="${CONDA_PREFIX}/share/trimmomatic-0.36-6/adapters/TruSeq3-PE.fa"
if [ ! -f "${ADAPTER_FILE}" ]; then
    # Fallback: search for any TruSeq3-PE.fa
    ADAPTER_FILE=$(find / -name "TruSeq3-PE.fa" 2>/dev/null | head -1)
fi
if [ ! -f "${ADAPTER_FILE}" ]; then
    echo "ERROR: TruSeq3-PE.fa not found. Specify path manually."
    exit 1
fi

trimmomatic PE -threads "${THREADS}" \
    "${R1}" "${R2}" \
    "${SAMPLE}_clean_R1.fastq.gz" "${SAMPLE}_unpaired_R1.fastq.gz" \
    "${SAMPLE}_clean_R2.fastq.gz" "${SAMPLE}_unpaired_R2.fastq.gz" \
    ILLUMINACLIP:"${ADAPTER_FILE}":2:30:10 \
    LEADING:3 TRAILING:3 \
    SLIDINGWINDOW:4:15 \
    MINLEN:36

echo "Trimming complete for sample ${SAMPLE}."
