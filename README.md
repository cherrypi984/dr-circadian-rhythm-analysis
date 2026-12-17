# Circadian rhythm genes in diabetic retinopathy (DR)

Re-implementation of the bioinformatics pipeline of **Ling et al. 2023, *Front Immunol* 14:1260350**, "Identification of key genes modules linking diabetic retinopathy and circadian rhythm", run on the public human retina RNA-seq dataset **GEO: [GSE160306](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160306)**.

**Question:** which circadian-rhythm-related genes change in the diabetic retinopathy retina, and what do they point to?

> This is a hypothesis-generating re-analysis, not a replication of the paper's exact numbers. Settings differ slightly from the paper (see [Limitations](#limitations)), so the gene lists differ too.

## Data

59 retina samples: **20 normal** and **39 DR** (19 NPDR, 15 NPDR + DME, 5 PDR + DME). The 20 diabetic samples without retinopathy are excluded. The script downloads the count matrix from GEO automatically.

## Pipeline

All steps are in [`DR_circadian_pipeline_complete.R`](DR_circadian_pipeline_complete.R) (random seed 2023).

1. Load counts, map to gene symbols, filter low-count genes, PCA quality check
2. Circadian score per sample with GSVA (MSigDB GO:BP gene sets with "CIRCADIAN" in the name), split at the median into High/Low
3. Differential expression with DESeq2: DR vs normal, and high vs low circadian score
4. Co-expression modules with WGCNA (5,000 most variable genes) and module-trait correlation
5. Overlap of the three gene lists, then LASSO to choose key genes, tested with Wilcoxon (BH adjusted)
6. Interpretation: Gene Ontology, Hallmark GSEA, immune cell scores (ssGSEA, 24 signatures) and chemical links (Comparative Toxicogenomics Database)

## Key results

| Result | Value |
|---|---|
| Low circadian score | 24/39 DR (62%) vs 6/20 normal (30%) |
| DEGs, DR vs normal | 707 (441 up, 266 down in DR) |
| DEGs, high vs low circadian score | 763 (391 up, 372 down in high) |
| Key WGCNA module | brown, 504 genes (r = 0.33 with DR, p = 0.011) |
| Overlap of all three analyses | COL1A2, ZPLD1, LINC01508, ANO1, IGFN1, SH3TC2-DT |
| Key genes after LASSO | ZPLD1, IGFN1, SH3TC2-DT, LINC01508 (all higher in DR) |
| Pathways up in DR | interferon alpha/gamma response, coagulation, DNA repair, EMT, complement, Notch |
| Pathways down in DR | oxidative phosphorylation, mTORC1, protein secretion, PI3K-AKT-mTOR |
| Immune cell scores differing (BH adj. p < 0.05) | Th1 cells, regulatory T cells |

Figures are in [`figures_improved/`](figures_improved/), for example:

![PCA](figures_improved/Figure_0a_PCA_by_disease_group.png)
![Key gene expression](figures_improved/Figure_12_key_gene_expression.png)

Tables are in [`results/`](results/) and a text summary is in [`summary_for_interpretation.txt`](summary_for_interpretation.txt).

## Limitations

- The four key genes pass a raw Wilcoxon p < 0.05, but their genome-wide DESeq2 adjusted p is 0.06 to 0.19. Treat them as candidates.
- Only 6 genes enter LASSO, so selection is fragile, and final p-values are computed after selection.
- DEG cut-offs use raw p < 0.05 and |log2FC| > 0.5, as the paper's volcano plots do. The paper's text says 0.05 for the fold change.
- Macula and periphery samples are pooled and tissue region is not adjusted for.
- Gene vs immune-cell correlations pool DR and normal samples and are not multiple-testing adjusted.
- No experimental validation. This run did not recover the paper's key genes.

## How to run

1. Install R (4.x) and open the project folder as the working directory
2. Run `DR_circadian_pipeline_complete.R`. Missing CRAN/Bioconductor packages install automatically; the GEO data and the CTD database file download on first run
3. Outputs are written to `results/`, `figures_improved/` and `summary_for_interpretation.txt`

R and package versions used are in [`results/sessionInfo.txt`](results/sessionInfo.txt).

## Reference

Ling et al. (2023). Identification of key genes modules linking diabetic retinopathy and circadian rhythm. *Frontiers in Immunology* 14:1260350. Data: GSE160306.
