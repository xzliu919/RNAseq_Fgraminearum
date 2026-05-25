#!/bin/bash
# =============================================================================
# Step 2: STAR Reference Genome Index & Read Alignment
# =============================================================================
# Description:
#   Builds a STAR genome index (one-time) and aligns cleaned paired-end reads
#   to the reference genome. Outputs a coordinate-sorted BAM file directly.
#
# Input:
#   - Reference genome FASTA: data/reference/FungiDB-68_FgraminearumPH-1_Genome.fasta
#   - Gene annotation GTF:   data/reference/FungiDB-68_FgraminearumPH-1.gtf
#   - Cleaned FASTQ files:   *_clean_R1.fastq.gz, *_clean_R2.fastq.gz
# Output:
#   - STAR genome index directory: Fgram_PH1_FungiDB68_Index/
#   - Coordinate-sorted BAM:      sample_Aligned.sortedByCoord.out.bam
#
# Usage:
#   bash 02_star_index_alignment.sh <R1.fastq.gz> <R2.fastq.gz> <sample_prefix>
#
# Example (alignment only):
#   bash 02_star_index_alignment.sh XRN2-3-3_clean_R1.fastq.gz XRN2-3-3_clean_R2.fastq.gz XRN2-3-3
#
# Note:
#   - Run with argument "index" to build the genome index first:
#       bash 02_star_index_alignment.sh index
#   - --sjdbOverhang should be set to (read_length - 1). Default 149 for 150bp PE.
# =============================================================================

set -euo pipefail

THREADS=8
GENOME_DIR="Fgram_PH1_FungiDB68_Index"
FASTA="../data/reference/FungiDB-68_FgraminearumPH-1_Genome.fasta"
GTF="../data/reference/FungiDB-68_FgraminearumPH-1.gtf"

# --------------------------------------------------
# Mode 1: Build genome index
# --------------------------------------------------
if [ $# -eq 1 ] && [ "$1" = "index" ]; then
    echo "Building STAR genome index..."
    mkdir -p "${GENOME_DIR}"
    # --genomeSAindexNbases: auto-calculated; for genomes < 100 Mbp, STAR's default
    # may be too large. Use log2(genome_len)/2 - 1 ≈ 11 for F. graminearum (38 Mbp).
    STAR --runMode genomeGenerate \
         --runThreadN "${THREADS}" \
         --genomeDir "${GENOME_DIR}" \
         --genomeFastaFiles "${FASTA}" \
         --sjdbGTFfile "${GTF}" \
         --sjdbOverhang 149 \
         --genomeSAindexNbases 11
    echo "STAR index built successfully."
    exit 0
fi

# --------------------------------------------------
# Mode 2: Align reads
# --------------------------------------------------
if [ $# -lt 3 ]; then
    echo "Usage:"
    echo "  Build index:  $0 index"
    echo "  Align reads:  $0 <R1.fastq.gz> <R2.fastq.gz> <sample_prefix>"
    exit 1
fi

R1="$1"
R2="$2"
SAMPLE="$3"

# Use /tmp for STAR FIFO (needed when working on Windows-mounted drives)
STAR_TMP="/tmp/STAR_tmp_${SAMPLE}_$$"
mkdir -p "${STAR_TMP}"

STAR --runThreadN "${THREADS}" \
     --genomeDir "${GENOME_DIR}" \
     --readFilesIn "${R1}" "${R2}" \
     --readFilesCommand zcat \
     --outSAMtype BAM SortedByCoordinate \
     --outFileNamePrefix "${SAMPLE}_" \
     --limitBAMsortRAM 30000000000 \
     --outTmpDir "${STAR_TMP}"

# Clean up temp directory
rm -rf "${STAR_TMP}"

echo "Alignment complete for sample ${SAMPLE}."

# Optional: index the BAM for downstream tools
# samtools index "${SAMPLE}_Aligned.sortedByCoord.out.bam"
