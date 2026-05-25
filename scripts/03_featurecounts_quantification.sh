#!/bin/bash
# =============================================================================
# Step 3: Gene-Level Quantification with featureCounts
# =============================================================================
# Description:
#   Counts the number of reads mapping to each gene (exon-level summarization)
#   using featureCounts from the Subread package. Outputs a raw count matrix
#   suitable for downstream differential expression analysis (edgeR / DESeq2).
#
# Input:
#   - Annotation GTF:    data/reference/FungiDB-68_FgraminearumPH-1.gtf
#   - Sorted BAM files:  *_Aligned.sortedByCoord.out.bam (one per sample)
# Output:
#   - Raw count table:   results/all_samples_raw_counts.txt
#
# Usage:
#   bash 03_featurecounts_quantification.sh <bam1> <bam2> ... <bamN>
#
# Example:
#   bash 03_featurecounts_quantification.sh sample1_Aligned.sortedByCoord.out.bam sample2_Aligned.sortedByCoord.out.bam
#
# Parameters:
#   -p          : paired-end reads
#   -t exon     : count reads/fragments on exon features
#   -g gene_id  : summarize at gene level using gene_id attribute
#   -T          : number of CPU threads
# =============================================================================

set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: $0 <bam1> <bam2> ... <bamN>"
    exit 1
fi

THREADS=8
GTF="../data/reference/FungiDB-68_FgraminearumPH-1.gtf"
OUTDIR="../results"
mkdir -p "${OUTDIR}"

featureCounts -T "${THREADS}" \
              -p \
              -t exon \
              -g gene_id \
              -a "${GTF}" \
              -o "${OUTDIR}/all_samples_raw_counts.txt" \
              "$@"

echo "Quantification complete. Results saved to ${OUTDIR}/all_samples_raw_counts.txt"
