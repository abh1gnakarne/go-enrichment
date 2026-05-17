# Promoter Region Extraction and Functional Genomics Analysis

## Introduction

This project focuses on identifying promoter regions from human gene annotation data in a strand-aware manner. The generated promoter coordinates can later be used for:

- Transcription factor motif discovery
- Regulatory sequence analysis
- Gene Ontology (GO) enrichment studies
- Functional genomics workflows

The workflow was implemented using Linux command-line tools within a Conda/Mamba environment.

---

# Project Files

| Filename | Description |
|---|---|
| `tss_coordinates.bed` | Processed BED file containing TSS coordinates |
| `Promotors_500bp.bed` | Final 500 bp strand-aware promoter regions |

---

# Software Requirements

The following tools were used in the analysis:

- `bedtools`
- `samtools`
- `EMBOSS`
- `mamba / conda`

---

# Environment Configuration

## Create Environment

```bash
mamba create -n go_enrichment python=3.12
```

## Activate Environment

```bash
mamba activate go_enrichment
```

## Install Required Packages

```bash
mamba install -c bioconda bedtools samtools emboss
```

---

# Input Datasets

## Human Reference Genome

Genome assembly used:

```text
hg38
```

Downloaded from UCSC Genome Browser:

```text
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/
```

Downloaded genome file:

```text
hg38.fa.gz
```

---

## Gene Annotation File

Annotation dataset used for extracting TSS positions:

```text
human_gene_annotation.tsv.gz
```

---

# Step 1 — Genome Indexing

The FASTA genome file was indexed using `samtools`.

```bash
samtools faidx hg38.fa
```

A chromosome size file was then generated:

```bash
cut -f1,2 hg38.fa.fai > hg38.genome
```

This genome size file is required by `bedtools`.

---

# Step 2 — Generate TSS Coordinates

The annotation file was converted into BED format using an AWK-based preprocessing pipeline.

## BED File Structure

| Column | Information |
|---|---|
| 1 | Chromosome |
| 2 | Start Coordinate |
| 3 | End Coordinate |
| 4 | Unique Gene Identifier |
| 5 | Placeholder Score |
| 6 | Strand Orientation |

---

## Conversion Command

```bash
zcat human_gene_annotation.tsv.gz | \
awk 'BEGIN{OFS="\t"}
NR>1{

    if($8==-1 || $8=="" || $7=="")
        next

    chrom="chr"$5

    if(chrom=="chrMT")
        chrom="chrM"

    tss=$8 + 0

    strand="+"

    if($6==-1)
        strand="-"

    print chrom, tss, tss+1, chrom"@"tss"-"(tss+1)"|"$7, ".", strand
}' > tss_coordinates_raw.bed
```

---

# Step 3 — Remove Invalid Chromosomes

Chromosomes absent from the genome index were filtered out.

```bash
grep -Fwf <(cut -f1 hg38.genome) \
tss_coordinates_raw.bed \
> tss_coordinates.bed
```

---

# Step 4 — Create Strand-Aware Promoter Regions

Promoter coordinates extending 500 bp upstream of the TSS were generated using `bedtools slop`.

```bash
bedtools slop \
-i tss_coordinates.bed \
-g hg38.genome \
-l 500 \
-r 0 \
-s \
> Promotors_500bp.bed
```

---

# Strand-Specific Coordinate Expansion

The `-s` option ensures that promoter extension occurs relative to gene orientation.

## Positive Strand (`+`)

Extension occurs toward lower genomic coordinates.

Example:

```text
TSS: 1000
Promoter: 500–1000
```

---

## Negative Strand (`-`)

Extension occurs toward higher genomic coordinates.

Example:

```text
chrM    4400    4901    chrM@4400-4401|MT-TQ    .    -
```

---

# Final Output

The final output generated:

```text
Promotors_500bp.bed
```

contains strand-aware promoter regions suitable for downstream analyses such as:

- Motif scanning
- Regulatory sequence analysis
- Transcription factor binding prediction
- GO enrichment analysis

---