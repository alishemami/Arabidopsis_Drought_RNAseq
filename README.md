# Arabidopsis Drought RNA-seq Reanalysis

This project reanalyzes publicly available RNA-seq data from *Arabidopsis thaliana* roots to study the transcriptional response of wild-type plants to drought stress.

The data come from the following study:

**Overexpression of the vascular brassinosteroid receptor BRL3 confers drought resistance without penalizing plant growth**  
*Nature Communications* (2018)  
https://www.nature.com/articles/s41467-018-06861-3

## Project aim

For Phase 1, I focused on a simple comparison:

**WT drought vs WT water**

The goal was to build and understand a complete RNA-seq workflow, from sequencing quality control to differential expression and functional enrichment.

This project is a reanalysis of the published dataset rather than an exact reproduction of the original pipeline.

## Results at a glance

The drought and water samples separated clearly in the PCA and sample-distance analysis.

After filtering, 20,291 genes were tested with DESeq2. Of these, 3,615 had an adjusted p-value below 0.05. Using an additional |log2 fold change| cutoff of 1, I found 877 
upregulated and 543 downregulated genes.

Known drought-responsive genes such as RD22 and RAB18 showed strong induction under drought. GO enrichment also highlighted processes related to water deprivation and 
other stress responses.

## Samples

For this analysis, I used six wild-type (Col-0) Arabidopsis root samples from the published dataset.

Three samples were collected under drought conditions and three were water-treated controls. Each group had three biological replicates.

The sample IDs and accession numbers are listed in [metadata/metadata.csv](metadata/metadata.csv).

## Analysis workflow

I started by checking the raw sequencing reads with FastQC and summarizing the reports with MultiQC.

The overall read quality looked good, so I decided not to trim the reads before alignment.

The reads were then aligned to the Arabidopsis TAIR10 reference genome using HISAT2. After alignment, I used featureCounts to generate a gene-level count matrix.

Differential expression analysis was done in R with DESeq2.

The main workflow was:

```text
FASTQ
  |
  v
FastQC / MultiQC
  |
  v
HISAT2
  |
  v
featureCounts
  |
  v
DESeq2
  |
  +-- PCA and sample clustering
  +-- Differential expression
  +-- Volcano plot and heatmap
  +-- Drought marker genes
  +-- GO enrichment
```

## Quality control

The FastQC reports did not show a clear quality problem that made trimming necessary, so I kept the reads untrimmed for this reanalysis.

This is one difference from the original study, where 5 bases were removed from the 3' end of the reads.

The combined QC report is available in [multiqc/multiqc_report.html](multiqc/multiqc_report.html).

## Alignment and counting

The reads were aligned against the TAIR10 Arabidopsis reference genome with HISAT2.

Gene counts were generated with featureCounts using the TAIR10 gene annotation.

The RNA-seq data were treated as single-end and reverse-stranded.

Across the six samples, about 89-92% of reads were assigned to genes by featureCounts.

The count matrix used for downstream analysis is available in `counts/gene_counts.txt`.

## Differential expression analysis

Before running DESeq2, I removed very low-count genes.

A gene was kept if it had at least 10 reads in at least 3 samples.

After filtering, **20,291 genes** remained.

The comparison used in Phase 1 was:

**drought vs water**

Water was used as the reference condition, so a positive log2 fold change means higher expression under drought.

For the main DEG set, I used:

```text
adjusted p-value < 0.05
|log2 fold change| >= 1
```

The final results were:

- 3,615 genes with adjusted p-value < 0.05
- 877 strongly upregulated genes
- 543 strongly downregulated genes

The full DESeq2 result tables are available in the `results/` directory.

## PCA and sample similarity

I used a variance-stabilizing transformation before PCA and sample-distance analysis.

The PCA showed a clear separation between drought and water samples, and the biological replicates grouped by treatment.

This suggests that treatment is one of the main sources of expression variation in this dataset.

![PCA](results/PCA_drought_vs_water.png)

The sample-distance heatmap showed a similar pattern, with drought samples clustering together and water samples clustering together.

![Sample distance heatmap](results/sample_distance_heatmap.png)

## Differentially expressed genes

The volcano plot shows both the size of the expression change and its statistical significance.

Genes on the right are more highly expressed under drought, while genes on the left are lower under drought.

![Volcano plot](results/volcano_drought_vs_water.png)

I also plotted the 30 most significant strong DEGs.

Their expression patterns clearly separated drought and water samples.

![Top 30 DEGs](results/top30_DEG_heatmap.png)

## Drought marker genes

As a simple biological check, I looked at three drought-associated genes: RD22, RAB18 and RD26.

RD22 showed strong induction under drought, with a log2 fold change of about 3.06 and an adjusted p-value of about 1.2e-40.

![RD22 expression](results/RD22_expression.png)

RAB18 showed an even stronger response, with a log2 fold change of about 4.66 and an adjusted p-value of about 1.2e-34.

![RAB18 expression](results/RAB18_expression.png)

RD26 had a smaller positive change, with a log2 fold change of about 0.50, but it was not statistically significant in this comparison.

![RD26 expression](results/RD26_expression.png)

The exact values for these genes are saved in `results/drought_marker_results.csv`.

## GO enrichment

I performed Gene Ontology Biological Process enrichment separately for strongly upregulated and strongly downregulated genes using clusterProfiler.

Among the upregulated genes, several enriched terms were related to stress responses, including:

- response to water
- response to water deprivation
- response to salt stress
- response to cold
- response to jasmonic acid

These results are consistent with the activation of overlapping stress-response programs during drought.

![GO enrichment of upregulated genes](results/GO_upregulated_BP.png)

For the downregulated genes, enriched terms included processes related to nutrient response, starvation, transport, cytokinin-related responses and metabolism.

![GO enrichment of downregulated genes](results/GO_downregulated_BP.png)

The complete GO enrichment tables are also available in the `results/` directory.

## How this analysis differs from the original study

This project uses the same published dataset, but it is not an exact reproduction of the original RNA-seq pipeline.

The original study used HTSeq for gene counting and edgeR with TMM normalization for differential expression.

In this reanalysis, I used featureCounts for gene counting and DESeq2 for differential expression.

I also chose not to trim the reads because the FastQC results looked good enough to continue without trimming.

Another important difference is the biological question. The original paper focused heavily on the effect of BRL3 overexpression and its interaction with drought.

For Phase 1, I intentionally kept the analysis simpler and focused only on:

**WT drought vs WT water**

This allowed me to build and understand the full RNA-seq workflow before moving to a more complex experimental design.

## Repository structure

```text
Arabidopsis_Drought_RNAseq/
├── counts/
│   ├── gene_counts.txt
│   └── gene_counts.txt.summary
├── metadata/
│   └── metadata.csv
├── multiqc/
│   └── multiqc_report.html
├── results/
├── scripts/
│   ├── hisat2_alignment.sh
│   ├── alignment_qc.sh
│   └── deseq2_analysis.R
├── .gitignore
└── Arabidopsis_Drought_RNAseq.Rproj
```

Raw FASTQ files, BAM files, the reference genome and HISAT2 index files are not included in the repository because of their size.

## Reproducibility

The main R analysis is contained in [scripts/deseq2_analysis.R](scripts/deseq2_analysis.R).

I tested the script from a fresh R session to make sure the analysis could run from beginning to end without relying on objects left in memory from previous sessions.

The R environment and package versions are recorded in [results/sessionInfo.txt](results/sessionInfo.txt).

The analysis was run with R 4.5.1 and DESeq2 1.50.2.

## Next step

Phase 1 focuses only on the drought response in wild-type plants.

A possible Phase 2 will add the BRL3-overexpression samples and use a model that can test genotype, drought treatment and their interaction.
