# Promoter Region Extraction and Functional Genomics Analysis

## Introduction

This project extracts promoter regions from human gene annotation data using a strand-aware approach. Promoter regions are important DNA sequences located near transcription start sites (TSS) and are commonly used in functional genomics studies.

---

# Software Used

* bedtools
* EMBOSS
* conda

---

# Input Files

| File                           | Description             |
| ------------------------------ | ----------------------- |
| `hg38.fa`                      | Human reference genome  |
| `human_gene_annotation.tsv.gz` | Gene annotation dataset |

---

# Workflow

## Step 1 — Create Environment

```bash
conda create -n go_enrichment python=3.12
conda activate go_enrichment
conda install -c bioconda bedtools samtools emboss
```

---

## Step 2 — Index the Genome

A genome size file was then created:

```bash
cut -f1,2 hg38.fa.fai > hg38.genome
```

This file is required for promoter extension using BEDTools.

---

## Step 3 — Generate TSS Coordinates

The annotation file was converted into BED format using AWK.

```bash
zcat human_gene_annotation.tsv.gz | \
awk 'BEGIN{OFS="\t"}
NR>1{
    if($8==-1 || $8=="" || $7=="") next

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

## Step 4 — Remove Invalid Chromosomes

Chromosomes not present in the genome index were filtered out.

```bash
grep -Fwf <(cut -f1 hg38.genome) \
tss_coordinates_raw.bed \
> tss_coordinates.bed
```

---

## Step 5 — Create Promoter Regions

Promoter regions extending 500 bp upstream of each TSS were generated using BEDTools.

```bash
bedtools slop \
-i tss_coordinates.bed \
-g hg38.genome \
-l 500 \
-r 0 \
-s \
> Promotors_500bp.bed
```

The `-s` option makes the extension strand-aware.

* For `+` strand genes, extension occurs toward smaller coordinates.
* For `-` strand genes, extension occurs toward larger coordinates.

Example:

```text
chrM    4400    4901    chrM@4400-4401|MT-TQ    .    -
```

---

# Output Files

| File                  | Description             |
| --------------------- | ----------------------- |
| `Genes_TSS_FInal.bed` | Cleaned TSS coordinates |
| `Promoters_500_bp.bed` | Final promoter regions  |

---

