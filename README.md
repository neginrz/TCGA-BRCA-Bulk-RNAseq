# TCGA-BRCA Bulk RNA-seq Analysis

**Author:** Negin Rezaee

## Project Overview

This project presents an exploratory bulk RNA-seq analysis of breast cancer using gene expression count data obtained from the NCI Genomic Data Commons (GDC).

The analysis compares one breast cancer tumor sample with one normal breast tissue sample to investigate differences in gene expression, with a particular focus on cell-cycle-related genes and biological pathways.

The project includes gene expression comparison, Gene Ontology (GO) enrichment analysis, KEGG pathway analysis, and visualization of selected cell-cycle-related genes.

## Data Source

RNA-seq data were obtained from the **NCI Genomic Data Commons (GDC) Data Portal**:

https://portal.gdc.cancer.gov/

The input files are GDC STAR gene-count TSV files.

**Input file information:**

- Normal sample: `308e15c9-16b0-4f24-b9dc-e9dc91038579.rna_seq.augmented_star_gene_counts.tsv`
- Tumor sample: `58b399a0-3070-44aa-9a40-f0e2c0fea0fc.rna_seq.augmented_star_gene_counts.tsv`

Sample classifications should be verified using the corresponding GDC sample metadata.

Raw data files are not included in this repository.

See [`data/README.md`](data/README.md) for input-file instructions.

## Analysis Workflow

The analysis was performed using R and includes the following steps:

1. Importing GDC STAR gene-count TSV files.
2. Checking gene ID consistency between tumor and normal samples.
3. Selecting protein-coding genes.
4. Extracting unstranded gene counts.
5. Combining tumor and normal count data.
6. Removing all-zero genes.
7. Creating a gene count matrix.
8. Normalizing gene counts using DESeq2 median-ratio size-factor normalization.
9. Calculating descriptive log2 fold changes using a pseudocount of 1.
10. Identifying the 50 genes with the highest positive and 50 genes with the highest negative log2 fold changes.
11. Performing Gene Ontology (GO) enrichment analysis.
12. Performing KEGG pathway enrichment analysis.
13. Exploring cell-cycle-related genes and their expression patterns.
14. Generating graphical visualizations of gene expression and enriched biological pathways.

## Results and Visualizations

### 1. Top 100 Genes by Descriptive Log2 Fold Change

This visualization presents the 50 genes with the highest positive and 50 genes with the highest negative descriptive log2 fold changes.

Red bars represent upregulated genes, while blue bars represent downregulated genes.

![Top 100 Genes by Descriptive Log2 Fold Change](results/figures/Barplot100downup.jpeg)

### 2. Gene Ontology (GO) Enrichment Analysis

GO enrichment analysis was performed separately for upregulated and downregulated gene sets to explore their associated biological processes.

#### 2.1 Downregulated Genes

**GO Enrichment Bar Plot**

![GO Downregulated Bar Plot](results/figures/barplotGOdown.jpeg)

**GO Enrichment Dot Plot**

![GO Downregulated Dot Plot](results/figures/dotplotGOdown.jpeg)

#### 2.2 Upregulated Genes

**GO Enrichment Bar Plot**

![GO Upregulated Bar Plot](results/figures/BarplotGOUP.jpeg)

**GO Enrichment Dot Plot**

![GO Upregulated Dot Plot](results/figures/dotplotGOup.jpeg)

### 3. KEGG Pathway Enrichment Analysis

KEGG pathway enrichment analysis was conducted to identify biological pathways associated with the upregulated and downregulated gene sets.

#### 3.1 Downregulated Genes

![KEGG Downregulated Dot Plot](results/figures/dotplotKEGGdown.jpeg)

#### 3.2 Upregulated Genes

![KEGG Upregulated Dot Plot](results/figures/dotplotKEGGup.jpeg)

### 4. Cell-Cycle-Related Gene Analysis

The cell cycle pathway (hsa04110) was further explored using selected cell-cycle-related genes.

A lollipop plot was generated to visualize the descriptive log2 fold changes of genes associated with the cell cycle pathway.

![Cell Cycle Lollipop Plot](results/figures/lollipopplotcellcyclefromKEGG.jpeg)

## Biological Pathway Analysis

Gene Ontology enrichment analysis was performed using the `clusterProfiler` package and the human annotation database `org.Hs.eg.db`.

KEGG pathway enrichment analysis was also performed to identify potentially relevant biological pathways.

For exploratory enrichment analysis, genes with log2 fold change greater than +1 were classified as upregulated, while genes with log2 fold change below -1 were classified as downregulated.

The cell cycle pathway (hsa04110) was additionally investigated to explore the expression patterns of selected cell-cycle-related genes.

## Software and Packages

The analysis was performed in R using the following packages:

- DESeq2
- dplyr
- ggplot2
- readr
- clusterProfiler
- org.Hs.eg.db
- enrichplot

## Repository Structure

```text
TCGA-BRCA-Bulk-RNAseq/
│
├── README.md
│
├── scripts/
│   └── RNAseq_Analysis.R
│
├── data/
│   └── README.md
│
└── results/
    │
    ├── figures/
    │   ├── Barplot100downup.jpeg
    │   ├── BarplotGOUP.jpeg
    │   ├── barplotGOdown.jpeg
    │   ├── dotplotGOdown.jpeg
    │   ├── dotplotGOup.jpeg
    │   ├── dotplotKEGGdown.jpeg
    │   ├── dotplotKEGGup.jpeg
    │   └── lollipopplotcellcyclefromKEGG.jpeg
    │
    └── tables/
```

## How to Run

1. Clone or download this repository.
2. Download the two GDC STAR gene-count TSV files from the GDC Data Portal.
3. Verify the normal and tumor sample classifications using GDC sample metadata.
4. Place both input files in the `data/` directory.
5. Rename the input files to `normal.tsv` and `tumor.tsv`, respectively, if required by the analysis script.
6. Open `scripts/RNAseq_Analysis.R` in RStudio.
7. Set the working directory to the repository root.
8. Install the required R packages if they are not already installed.
9. Run the analysis script.

The script generates output tables in `results/tables/` and graphical visualizations in `results/figures/`.

## Important Statistical Limitations

This project uses only one tumor sample and one normal sample.

Because biological replicates are not available, biological dispersion cannot be reliably estimated and inferential differential expression testing cannot be performed.

Therefore:

- Log2 fold changes are descriptive and exploratory.
- Upregulated and downregulated classifications represent observed expression ratios only.
- GO and KEGG enrichment results should be interpreted as exploratory findings.
- Enrichment p-values do not establish cohort-level statistical evidence.
- The results cannot be generalized to the entire breast cancer population.
- Further studies using biological replicates are required to validate these findings.

## Conclusion

This project provides an exploratory comparison of gene expression between breast cancer tumor and normal breast tissue samples.

The analysis focuses on gene expression changes, functional enrichment, biological pathway identification, and cell-cycle-related gene expression patterns.

The results suggest potentially relevant biological processes and pathways, including cell cycle regulation, DNA replication, chromosome segregation, signaling pathways, and immune-related biological processes. These findings should be interpreted as exploratory observations rather than validated biological conclusions.

Overall, this project demonstrates a computational bulk RNA-seq analysis workflow using publicly available TCGA-related data and R/Bioconductor tools.

## Author

**Negin Rezaee**

GitHub Repository: [TCGA-BRCA-Bulk-RNAseq](https://github.com/neginrz/TCGA-BRCA-Bulk-RNAseq)
