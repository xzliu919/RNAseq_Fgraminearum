# RNA-seq Analysis Pipeline for *Fusarium graminearum*

A complete RNA-seq analysis pipeline for studying gene expression in
*Fusarium graminearum* (strain PH-1), covering quality control, alignment,
quantification, differential expression analysis, batch correction, and
time-series clustering.

## Overview

```
Raw FASTQ
    │
    ├── 01_quality_control_trimmomatic.sh    (Trimmomatic: adapter + quality trim)
    │
Clean FASTQ
    │
    ├── 02_star_index_alignment.sh           (STAR: genome index + alignment)
    │
Sorted BAM
    │
    ├── 03_featurecounts_quantification.sh   (featureCounts: gene-level counts)
    │
Raw Count Matrix
    │
    └── 04_dge_batch_correction_clustering.R (edgeR → limma → Mfuzz)
        │
        ├── DEG results (|log2FC| > 1, FDR < 0.05)
        ├── Batch-corrected logCPM matrix
        └── Mfuzz time-series clusters
```

## Repository Structure

```
RNAseq_Fgraminearum/
├── README.md                          # This file (English)
├── README.zh-CN.md                    # Documentation in Chinese
├── scripts/
│   ├── 01_quality_control_trimmomatic.sh
│   ├── 02_star_index_alignment.sh
│   ├── 03_featurecounts_quantification.sh
│   └── 04_dge_batch_correction_clustering.R
├── data/
│   ├── reference/
│   │   ├── FungiDB-68_FgraminearumPH-1_Genome.fasta  # Reference genome
│   │   └── FungiDB-68_FgraminearumPH-1.gff           # Genome annotation
│   └── raw/                                           # Raw FASTQ files
└── results/                                           # Output directory
```

## Requirements

### Software

| Tool       | Version  | Source                                              |
|------------|----------|-----------------------------------------------------|
| Trimmomatic| ≥ 0.39   | http://www.usadellab.org/cms/?page=trimmomatic      |
| STAR       | ≥ 2.7.10 | https://github.com/alexdobin/STAR                   |
| Subread    | ≥ 2.0    | https://subread.sourceforge.net/                    |
| R          | ≥ 4.1    | https://www.r-project.org/                          |
| Java       | ≥ 8      | Required by Trimmomatic                             |

### R Packages (install via BiocManager)

```r
install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma"))
BiocManager::install("Mfuzz")
```

### Reference Data

- **Genome FASTA**: `FungiDB-68_FgraminearumPH-1_Genome.fasta`
  (download from [FungiDB](https://fungidb.org))
- **GTF/GFF annotation**: `FungiDB-68_FgraminearumPH-1.gff`
  (convert GFF to GTF if needed using `gffread`)

## Pipeline Steps

### Step 1: Quality Control & Adapter Trimming

**Script**: `scripts/01_quality_control_trimmomatic.sh`

Removes adapter sequences and low-quality bases from raw paired-end
FASTQ reads using Trimmomatic.

```bash
# Single sample
bash scripts/01_quality_control_trimmomatic.sh \
    data/raw/sample_R1.fq.gz \
    data/raw/sample_R2.fq.gz \
    sample_name

# Batch processing (example)
for R1 in data/raw/*_1.fq.gz; do
    R2="${R1/_1.fq.gz/_2.fq.gz}"
    sample=$(basename "$R1" "_1.fq.gz")
    bash scripts/01_quality_control_trimmomatic.sh "$R1" "$R2" "$sample"
done
```

**Key parameters**:

| Parameter      | Value   | Description                                         |
|----------------|---------|-----------------------------------------------------|
| ILLUMINACLIP   | 2:30:10 | Match score for adapter trimming                    |
| LEADING/TRAILING | 3    | Trim bases with quality < 3 at ends                 |
| SLIDINGWINDOW  | 4:15    | 4-nt window, cut if mean quality < 15               |
| MINLEN         | 36      | Discard reads shorter than 36 bp                    |

**Output**:
- `sample_clean_R1.fastq.gz` / `sample_clean_R2.fastq.gz` — Cleaned
  paired-end reads
- `sample_unpaired_R1.fastq.gz` / `sample_unpaired_R2.fastq.gz` —
  Orphaned reads (one mate survived, the other did not)

---

### Step 2: STAR Index & Alignment

**Script**: `scripts/02_star_index_alignment.sh`

#### Build genome index (one-time)

```bash
bash scripts/02_star_index_alignment.sh index
```

Index files are written to `Fgram_PH1_FungiDB68_Index/`.

#### Align reads

```bash
bash scripts/02_star_index_alignment.sh \
    sample_clean_R1.fastq.gz \
    sample_clean_R2.fastq.gz \
    sample_name
```

**Key parameters**:

| Parameter          | Value    | Description                              |
|--------------------|----------|------------------------------------------|
| --sjdbOverhang     | 149      | Read length − 1 (here 150 bp − 1)        |
| --outSAMtype       | BAM SortedByCoordinate | Coordinate-sorted BAM         |
| --limitBAMsortRAM  | 30 GB    | Maximum RAM for BAM sorting              |

**Output**:
- `sample_Aligned.sortedByCoord.out.bam` — Coordinate-sorted alignment
- `sample_Log.final.out` — Alignment statistics summary

---

### Step 3: Gene-Level Quantification

**Script**: `scripts/03_featurecounts_quantification.sh`

Counts reads mapping to exons and summarizes at the gene level.

```bash
bash scripts/03_featurecounts_quantification.sh \
    sample1_Aligned.sortedByCoord.out.bam \
    sample2_Aligned.sortedByCoord.out.bam \
    sample3_Aligned.sortedByCoord.out.bam
```

**Key parameters**:

| Parameter | Value  | Description                        |
|-----------|--------|------------------------------------|
| -p        | —      | Paired-end reads                   |
| -t exon   | —      | Count exon features                |
| -g gene_id| —      | Summarize by gene_id               |
| -T        | 8      | CPU threads                        |

**Output**:
- `results/all_samples_raw_counts.txt` — Raw count matrix, genes in rows
  and samples in columns

---

### Step 4 & 5: Differential Expression, Batch Correction & Clustering

**Script**: `scripts/04_dge_batch_correction_clustering.R`

An integrated R pipeline that performs three major analyses:

```bash
Rscript scripts/04_dge_batch_correction_clustering.R
```

#### 4a. Differential Expression (edgeR)

- **Design**: Includes batch as a blocking factor
  (`~ Batch + Timepoint`) to account for batch effects.
- **Model**: Quasi-likelihood negative binomial GLM (glmQLFit).
- **Contrast**: e.g., 48h vs 24h.
- **Threshold**: `|log2FC| > 1` and `FDR < 0.05`.

#### 4b. Batch Effect Correction (limma)

- Converts counts to logCPM.
- Uses `removeBatchEffect` to remove batch variation while preserving
  biological contrasts (Timepoint).
- The corrected matrix is used for downstream clustering.

#### 4c. Time-Series Clustering (Mfuzz)

- Fuzzy c-means clustering applied to batch-corrected logCPM values of
  significant DEGs.
- Replicate values are averaged per time point to obtain expression trends.
- The optimal fuzzifier `m` is estimated automatically via `mestimate()`.
- Plot saved to `results/mfuzz_clusters.pdf`.

**Output**:
- DEG list with logFC, PValue, FDR
- Batch-corrected logCPM matrix
- Mfuzz cluster plot (`results/mfuzz_clusters.pdf`)

## Customization

### Adapting to Your Experimental Design

Edit the `targets` data.frame in
`scripts/04_dge_batch_correction_clustering.R` to match your sample
metadata:

```r
targets <- data.frame(
  Sample    = colnames(counts_data),
  Timepoint = factor(c("Control", "Control", "Treatment", "Treatment")),
  Batch     = factor(c("B1", "B2", "B1", "B2"))
)
```

### Adjusting Mfuzz Cluster Count

Change the `c` parameter in
`scripts/04_dge_batch_correction_clustering.R`:

```r
c_clusters <- 8  # or use cl.estimation for automated selection
```

### Converting GFF to GTF

STAR requires GTF format. Convert GFF to GTF with `gffread`:

```bash
gffread data/reference/FungiDB-68_FgraminearumPH-1.gff \
    -T -o data/reference/FungiDB-68_FgraminearumPH-1.gtf
```

## References

1. **Trimmomatic**: Bolger, A. M., Lohse, M., & Usadel, B. (2014).
   Trimmomatic: a flexible trimmer for Illumina sequence data.
   *Bioinformatics*, 30(15), 2114-2120.
2. **STAR**: Dobin, A., et al. (2013). STAR: ultrafast universal RNA-seq
   aligner. *Bioinformatics*, 29(1), 15-21.
3. **featureCounts**: Liao, Y., Smyth, G. K., & Shi, W. (2014).
   featureCounts: an efficient general purpose program for assigning
   sequence reads to genomic features. *Bioinformatics*, 30(7), 923-930.
4. **edgeR**: Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010).
   edgeR: a Bioconductor package for differential expression analysis of
   digital gene expression data. *Bioinformatics*, 26(1), 139-140.
5. **limma**: Ritchie, M. E., et al. (2015). limma powers differential
   expression analyses for RNA-sequencing and microarray studies.
   *Nucleic Acids Research*, 43(7), e47.
6. **Mfuzz**: Kumar, L., & E. Futschik, M. (2007). Mfuzz: a software
   package for soft clustering of microarray data.
   *Bioinformation*, 2(1), 5-7.

## License

This project is provided for research and educational purposes. Please
cite the original publications listed above if you use this pipeline.
