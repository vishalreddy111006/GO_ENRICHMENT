# Understanding Biological Functions from a List of Genes

## Objective

The objective of this project is to generate strand-aware promoter regions (500 bp upstream of the Transcription Start Site, TSS) from human gene annotation data using `bedtools`.

---

# Files Included

| File | Description |
|---|---|
| `genes_tss_final.bed` | Cleaned BED file containing TSS coordinates |
| `promoters_500bp.bed` | Final strand-aware 500 bp promoter regions |

---

# Environment Setup

A Conda/Mamba environment was created using:

```bash
mamba create -n go_enrichment python=3.12
mamba activate go_enrichment
```

Required tools installed:

```bash
mamba install -c bioconda bedtools samtools emboss
```

---

# Input Data

## Human Genome

Human genome assembly (`hg38.fa`) downloaded from UCSC Genome Browser:

https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/

## Annotation File

```text
human_gene_annotation.tsv.gz
```

---

# Step 1 — Create Genome Index

```bash
samtools faidx hg38.fa
```

Generate chromosome size file:

```bash
cut -f1,2 hg38.fa.fai > hg38.genome
```

---

# Step 2 — Generate TSS BED File

The annotation file was converted into BED format using AWK.

BED columns:

| Column | Description |
|---|---|
| 1 | Chromosome |
| 2 | TSS start |
| 3 | TSS end (= TSS + 1) |
| 4 | Identifier (`chr@start-end|gene`) |
| 5 | Placeholder (`.`) |
| 6 | Strand (`+/-`) |

Command used:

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
}' > genes_tss_clean.bed
```

Remove chromosomes absent from the genome file:

```bash
grep -Fwf <(cut -f1 hg38.genome) genes_tss_clean.bed > genes_tss_final.bed
```

---

# Step 3 — Generate 500 bp Promoter Regions

Promoter regions were extended 500 bp upstream in a strand-aware manner using `bedtools slop`.

```bash
bedtools slop \
-i genes_tss_final.bed \
-g hg38.genome \
-l 500 \
-r 0 \
-s \
> promoters_500bp.bed
```

---

# Strand-Aware Extension

The `-s` option ensures correct upstream extension based on gene strand:

- `+` strand → extension toward smaller genomic coordinates
- `-` strand → extension toward larger genomic coordinates

Example:

```text
chrM    4400    4901    chrM@4400-4401|MT-TQ    .    -
```

The promoter region for a negative strand gene was correctly extended toward increasing coordinates.

---

# Final Output

The final output file:

```text
promoters_500bp.bed
```

contains strand-aware promoter coordinates for downstream motif analysis and GO enrichment studies.