# Arabidopsis Drought RNA-seq Reanalysis

This project is a reanalysis of publicly available RNA-seq data from *Arabidopsis thaliana* roots. I used the dataset to study how wild-type plants respond transcriptionally to drought stress and, at the same time, to build a complete RNA-seq workflow that I could understand and reproduce from start to finish.

The data come from:

**Overexpression of the vascular brassinosteroid receptor BRL3 confers drought resistance without penalizing plant growth**  
*Nature Communications* (2018)  
https://www.nature.com/articles/s41467-018-06861-3

## Project aim

For Phase 1, I kept the biological question simple:

**WT drought vs WT water**

The original paper includes BRL3-overexpressing plants and a more complex experimental design. I decided to start with the wild-type comparison first so I could work through the full pipeline before moving to genotype-by-treatment analysis.

This is therefore a reanalysis of the published dataset, not an exact reproduction of the original pipeline.

## Results at a glance

The drought and water samples separated clearly in both PCA and sample-distance analysis.

After filtering low-count genes, **20,291 genes** were tested with DESeq2.

The standard DESeq2 test identified **3,615 genes** with an adjusted p-value below 0.05.

I then used a stricter DESeq2 test with `lfcThreshold = 1`, which asks whether there is statistical evidence that the absolute log2 fold change is greater than 1, corresponding to a change greater than two-fold.

That stricter test identified:

- **275 thresholded DEGs**
- **181 upregulated genes**
- **94 downregulated genes**

Known drought-responsive genes such as **RD22** and **RAB18** showed strong induction under drought. GO enrichment of the thresholded DEG set was strongly associated with water deprivation, desiccation and other stress-related processes.

## Samples

I used six wild-type (Col-0) Arabidopsis root samples from the published dataset.

Three samples were collected under drought conditions and three were water-treated controls, giving three biological replicates per condition.

The sample names and accession numbers are listed in [metadata/metadata.csv](metadata/metadata.csv).

| Sample | Condition | GEO sample | SRA run |
| --- | --- | --- | --- |
| WT_Drought_1 | Drought | GSM3373992 | SRR7779219 |
| WT_Drought_2 | Drought | GSM3373993 | SRR7779220 |
| WT_Drought_3 | Drought | GSM3373994 | SRR7779221 |
| WT_Water_1 | Water | GSM3373998 | SRR7779225 |
| WT_Water_2 | Water | GSM3373999 | SRR7779226 |
| WT_Water_3 | Water | GSM3374000 | SRR7779227 |

All six are wild-type Col-0 mature root samples.

## Analysis workflow

I started by checking the raw sequencing reads with FastQC and summarizing the reports with MultiQC.

The read quality looked good overall, so I decided not to trim the reads before alignment.

The reads were aligned to the TAIR10 Arabidopsis reference genome with HISAT2. Gene-level counts were then generated with featureCounts, and the downstream analysis was carried out in R with DESeq2.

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
  +-- LFC threshold testing
  +-- LFC shrinkage and volcano plot
  +-- Drought marker genes
  +-- GO enrichment
```

## Quality control

FastQC did not show a clear quality problem that made trimming necessary, so I kept the reads untrimmed for this reanalysis.

This differs from the original study, where 5 bases were removed from the 3' end of the reads.

The combined QC report is available in [multiqc/multiqc_report.html](multiqc/multiqc_report.html).

## Alignment and gene counting

The reads were aligned against the TAIR10 Arabidopsis reference genome using HISAT2.

Gene-level counts were generated with featureCounts using the corresponding TAIR10 gene annotation.

The RNA-seq libraries were treated as single-end and reverse-stranded.

Across the six samples, approximately **89-92%** of reads were assigned to genes by featureCounts.

The count matrix used for downstream analysis is available in [counts/gene_counts.txt](counts/gene_counts.txt).

## Differential expression analysis

Before running DESeq2, I removed very low-count genes.

A gene was kept if it had at least 10 reads in at least 3 samples.

After filtering, **20,291 genes** remained.

The comparison was:

**drought vs water**

Water was used as the reference condition, so a positive log2 fold change means higher expression under drought.

### Standard DESeq2 test

The standard DESeq2 test identified **3,615 genes** with `padj < 0.05`.

This test asks whether gene expression differs from no change, or in other words whether the log2 fold change is different from zero.

### Effect-size filtering

As an exploratory step, I initially combined:

```text
padj < 0.05
|log2FoldChange| >= 1
```

This produced:

- 877 upregulated genes
- 543 downregulated genes
- 1,420 genes in total

This is useful as an effect-size filter, but the adjusted p-value in this analysis still comes from the test against `log2FC = 0`.

### Threshold-based statistical test

I then used DESeq2 with:

```text
lfcThreshold = 1
adjusted p-value < 0.05
```

This asks a stricter question: whether there is enough statistical evidence that the true expression change is greater than two-fold.

This analysis identified:

- **181 upregulated genes**
- **94 downregulated genes**
- **275 thresholded DEGs in total**

I kept both analyses in the project because they answer slightly different questions and the difference between them is informative.

## PCA and sample similarity

I used a variance-stabilizing transformation before PCA and sample-distance analysis.

The PCA showed a clear separation between drought and water samples, and the biological replicates grouped mainly by treatment.

This suggests that treatment is one of the major sources of expression variation in this dataset.

![PCA](results/PCA_drought_vs_water.png)

The sample-distance heatmap showed the same overall pattern, with drought samples clustering together and water samples clustering together.

![Sample distance heatmap](results/sample_distance_heatmap.png)

## Differentially expressed genes

For visualization, I used `apeglm` shrinkage to obtain more stable log2 fold-change estimates, especially for genes with higher uncertainty.

The updated volcano plot uses the shrunken log2 fold change on the x-axis. Gene significance is based on the stricter DESeq2 test against `|log2FC| > 1`.

![Volcano plot](results/volcano_drought_vs_water_shrunk.png)

I also plotted the 30 most significant genes from the effect-size-filtered DEG set.

Their expression patterns clearly separated drought and water samples.

![Top 30 DEGs](results/top30_DEG_heatmap.png)

## Drought marker genes

As a simple biological check, I looked at three drought-associated genes: **RD22**, **RAB18** and **RD26**.

### RD22

RD22 showed strong induction under drought.

- log2 fold change: about 3.06
- adjusted p-value: about 1.2e-40

![RD22 expression](results/RD22_expression.png)

### RAB18

RAB18 showed an even stronger response.

- log2 fold change: about 4.66
- adjusted p-value: about 1.2e-34

![RAB18 expression](results/RAB18_expression.png)

### RD26

RD26 showed a more modest positive shift under drought, with a log2 fold change of about 0.50, but the effect was not statistically significant in this WT comparison.

This contrasts with the much stronger induction of RD22 and RAB18. The current dataset does not establish why RD26 responded differently, but gene-specific response timing, tissue context and biological variability are possible factors worth investigating.

![RD26 expression](results/RD26_expression.png)

The exact marker-gene results are saved in [results/drought_marker_results.csv](results/drought_marker_results.csv).

## GO enrichment

I repeated Gene Ontology Biological Process enrichment using the stricter `lfcThreshold = 1` DEG set.

All genes that passed the initial expression filter were used as the background universe.

Among the 181 thresholded upregulated genes, the strongest enriched processes included:

- response to water deprivation
- response to water
- response to acid chemical
- response to cold
- response to desiccation
- response to salt stress

For example, **response to water deprivation** showed about **6.2-fold enrichment**, giving a clear biological link between the transcriptional response and drought treatment.

![GO enrichment of thresholded upregulated genes](results/GO_upregulated_lfcThreshold1_BP.png)

Among the 94 thresholded downregulated genes, enriched processes included:

- S-glycoside biosynthetic process
- glucosinolate biosynthetic process
- branched-chain amino acid metabolism
- L-leucine biosynthesis
- glycosyl compound metabolism

![GO enrichment of thresholded downregulated genes](results/GO_downregulated_lfcThreshold1_BP.png)

The corresponding GO enrichment tables are available in the `results/` directory.

## How this analysis differs from the original study

This project uses the same published dataset, but the analysis is not an exact reproduction of the original RNA-seq workflow.

The original study used HTSeq for gene counting and edgeR with TMM normalization for differential-expression analysis.

In this reanalysis, I used:

- HISAT2 for alignment
- featureCounts for gene-level counting
- DESeq2 for normalization and differential-expression analysis
- `apeglm` for log2 fold-change shrinkage

I also chose not to trim the reads because the FastQC results looked good enough to continue without trimming.

The biological question is also intentionally simpler. The original paper focuses heavily on BRL3 overexpression and its interaction with drought, while Phase 1 of this project only examines:

**WT drought vs WT water**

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
├── README.md
└── Arabidopsis_Drought_RNAseq.Rproj
```

Raw FASTQ files, BAM files, the reference genome and HISAT2 index files are not included in the repository because of their size.

They can be downloaded or regenerated from the public accessions and reference sources used for the analysis.

## Reproducibility

The main R analysis is contained in [scripts/deseq2_analysis.R](scripts/deseq2_analysis.R).

I tested the script from a fresh R session to make sure the analysis could run from beginning to end without relying on objects left in memory from previous sessions.

The R environment and package versions are recorded in [results/sessionInfo.txt](results/sessionInfo.txt).

The analysis was run with:

- R 4.5.1
- DESeq2 1.50.2
- clusterProfiler 4.18.4
- ggplot2 4.0.0

Command-line tool versions and exact reference-source details will also be documented as the pipeline is extended.

## Next step

Phase 1 focuses on the drought response in wild-type plants.

For Phase 2, I plan to add the BRL3-overexpression samples and move to a more complex design that can test genotype, drought treatment and the genotype-by-treatment interaction.

## License

The code in this repository is available under the [MIT License](LICENSE). The underlying sequencing data are from the original authors (BRL3 study, *Nature Communications*, 2018) and are not covered by this license.
