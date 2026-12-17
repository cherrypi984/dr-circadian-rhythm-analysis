###############################################################################
# Re-implementation of the bioinformatics pipeline of
# Ling et al. 2023, Front Immunol 14:1260350
# "Identification of key genes modules linking diabetic retinopathy and
#  circadian rhythm"  (GEO: GSE160306)
## STEP 0. SETUP
## ============================================================================
set.seed(2023)                       # makes LASSO folds / GSEA permutations repeatable
options(stringsAsFactors = FALSE, timeout = 1200)

cran_pkgs <- c("BiocManager", "data.table", "dplyr", "ggplot2", "glmnet",
               "pheatmap", "msigdbr", "tibble")
for (p in cran_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

bioc_pkgs <- c("GEOquery", "DESeq2", "GSVA", "impute", "preprocessCore", "GO.db",
               "WGCNA", "clusterProfiler", "org.Hs.eg.db", "enrichplot")
for (p in bioc_pkgs) if (!requireNamespace(p, quietly = TRUE))
  BiocManager::install(p, update = FALSE, ask = FALSE)

suppressPackageStartupMessages({
  library(GEOquery); library(DESeq2); library(GSVA); library(WGCNA)
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
  library(glmnet); library(pheatmap); library(ggplot2); library(msigdbr)
  library(data.table); library(dplyr)
})

# ---- Work folder: run the script from the project folder (the one holding this file) ----
# In RStudio: open the project folder / use Session > Set Working Directory > To Source File Location.
# Inputs are read from data/, outputs go to results/ and figures_improved/.
MANIT <- getwd()
for (d in c("data", "results", "figures_improved")) dir.create(d, showWarnings = FALSE)
message("Working folder: ", getwd())

## ---- Parameters ----------------------------------------
GSE_ID        <- "GSE160306"
P_CUT         <- 0.05   # paper uses RAW p < 0.05 (not adjusted) for DEGs
LFC_CUT       <- 0.5    # paper TEXT says 0.05, but its volcano plots have cut-off
                        # lines at about +/-0.5, so 0.5 is used (see notes)
N_WGCNA_GENES <- 5000   # genes (top by MAD) entering WGCNA
IMMUNE_GMT    <- "data/bindea_24_immune_cells.gmt"  # built automatically in Step 11 if missing

## ============================================================================
## STEP 1. DATA ACQUISITION  (GSE160306: 20 normal + 39 DR, RNA-seq)
## ============================================================================
# 1a. Sample annotation (phenotype table) from the series matrix
gse  <- getGEO(GSE_ID, GSEMatrix = TRUE, getGPL = FALSE, returnType = "ExpressionSet")
meta <- pData(gse[[1]])

# 1b. Supplementary file(s) holding the raw count matrix
if (length(list.files(file.path("data", GSE_ID))) == 0)
  getGEOSuppFiles(GSE_ID, baseDir = "data")
supp <- list.files(file.path("data", GSE_ID), full.names = TRUE)
print(supp)
# If several files are listed, set counts_file by hand to the RAW COUNTS file.
cand <- grep("count|raw|read", basename(supp), ignore.case = TRUE, value = TRUE)
counts_file <- if (length(supp) == 1) supp else
  if (length(cand) >= 1) file.path("data", GSE_ID, cand[1]) else
    stop("Several supplementary files and none looks like counts. ",
         "Set counts_file manually to one of: ", paste(basename(supp), collapse = ", "))
message("Using counts file: ", counts_file)

cnt <- fread(counts_file, data.table = FALSE)
genes_raw <- as.character(cnt[[1]])
mat <- as.matrix(cnt[, -1, drop = FALSE])
mode(mat) <- "numeric"

# 1c. Match count-matrix columns to GEO sample IDs (GSM...)
cn <- colnames(mat)
if (all(cn %in% rownames(meta))) {
  ids <- cn
} else if (all(cn %in% meta$title)) {
  ids <- rownames(meta)[match(cn, meta$title)]
} else stop("Count-matrix column names match neither GSM IDs nor 'title'. ",
            "Inspect colnames(mat) and meta$title and map them by hand.")
colnames(mat) <- ids

# 1d. Gene identifiers -> HGNC symbols (paper reports symbols, e.g. COL6A3)
if (mean(grepl("^ENSG", genes_raw)) > 0.5) {
  genes_raw <- sub("\\..*$", "", genes_raw)                    # drop version suffix
  genes_raw <- unname(mapIds(org.Hs.eg.db, keys = genes_raw, keytype = "ENSEMBL",
                             column = "SYMBOL", multiVals = "first"))
}
ok  <- !is.na(genes_raw) & genes_raw != ""
mat <- rowsum(mat[ok, , drop = FALSE], group = genes_raw[ok])  # sums duplicated symbols
if (!all(mat == round(mat), na.rm = TRUE)) {
  warning("Matrix is not integer counts; rounding. DESeq2 needs RAW counts.")
}
mat <- round(mat)

# 1e. Define DR vs Normal using the 'disease_group_detailed' field
# (GSE160306 has 79 samples: Control 20, Diabetic-without-retinopathy 20,
#  NPDR 19, NPDR + DME 15, PDR + DME 5. The paper's 39 DR = NPDR + NPDR+DME + PDR+DME.)
chr_cols <- grep("^characteristics", colnames(meta), value = TRUE)
txt <- apply(meta[, chr_cols, drop = FALSE], 1, paste, collapse = " | ")
detail <- ifelse(grepl("disease_group_detailed:", txt),
                 trimws(sub(".*disease_group_detailed: ([^|]+).*", "\\1", txt)), NA)
names(detail) <- rownames(meta)
print(table(detail, useNA = "ifany"))   # expect Control 20, Diabetic 20, NPDR 19, NPDR + DME 15, PDR + DME 5

keep_s <- names(detail)[detail %in% c("Control", "NPDR", "NPDR + DME", "PDR + DME")]
grp <- factor(ifelse(detail[keep_s] == "Control", "Normal", "DR"), levels = c("Normal", "DR"))
names(grp) <- keep_s
grp <- grp[intersect(colnames(mat), names(grp))]
mat <- mat[, names(grp)]
print(table(grp))                       # must be Normal 20, DR 39
stopifnot(identical(as.integer(table(grp)), c(20L, 39L)))

coldata <- data.frame(group = grp, row.names = names(grp))
# tissue region (macula / periphery) is recorded for each sample; used for PCA only
site_vec <- ifelse(grepl("tissue: Retina Macula", txt), "Macula",
            ifelse(grepl("tissue: Retina Periphery", txt), "Periphery", NA))
names(site_vec) <- rownames(meta)
coldata$site <- site_vec[rownames(coldata)]
print(table(coldata$group, coldata$site, useNA = "ifany"))

## ============================================================================
## STEP 2. CIRCADIAN-RHYTHM GENE SET (MSigDB)
## ============================================================================
# Paper: 300 circadian-rhythm genes from MSigDB after removing duplicates.
# The exact sets are not named; GO:BP sets with "CIRCADIAN" in the name are used.
go_bp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
cr_sets <- go_bp[grepl("CIRCADIAN", go_bp$gs_name), ]
cr_genes <- sort(unique(cr_sets$gene_symbol))
message("Circadian genes collected: ", length(cr_genes), " (paper: 300)")
message("Of which present in the count matrix: ", length(intersect(cr_genes, rownames(mat))))

## ============================================================================
## STEP 3. DIFFERENTIAL EXPRESSION, DR vs NORMAL  (DESeq2)
## ============================================================================
dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~ group)
keep <- rowSums(counts(dds) >= 10) >= 10         # drop very low-count genes
dds  <- dds[keep, ]
dds  <- DESeq(dds)
res_dr <- results(dds, contrast = c("group", "DR", "Normal"))   # log2FC = DR / Normal

get_degs <- function(res) {
  d <- as.data.frame(res); d <- d[!is.na(d$pvalue), ]
  d[d$pvalue < P_CUT & abs(d$log2FoldChange) > LFC_CUT, ]
}
deg_dr_tab <- get_degs(res_dr)
deg_dr <- rownames(deg_dr_tab)
message("DR vs Normal DEGs: ", length(deg_dr), "  up=", sum(deg_dr_tab$log2FoldChange > 0),
        " down=", sum(deg_dr_tab$log2FoldChange < 0), "   (paper: 1253; 690 up / 563 down)")
write.csv(as.data.frame(res_dr), "results/DESeq2_DR_vs_Normal_all.csv")

# Variance-stabilised expression (log-like scale) for heatmaps, GSVA, LASSO, correlations
vsd  <- vst(dds, blind = TRUE)
expr <- assay(vsd)

## ============================================================================
## STEP 4. CIRCADIAN-RHYTHM SCORE PER SAMPLE (GSVA) AND HIGH/LOW DEGs
## ============================================================================
cr_in <- intersect(cr_genes, rownames(expr))
gp <- gsvaParam(exprData = expr, geneSets = list(CRRS = cr_in), kcdf = "Gaussian")
cr_score <- gsva(gp)["CRRS", ]
cr_score <- cr_score[colnames(expr)]

coldata$cr_group <- factor(ifelse(cr_score > median(cr_score), "High", "Low"),
                           levels = c("Low", "High"))
coldata$cr_score <- cr_score
print(table(DR_group = coldata$group, CR_group = coldata$cr_group))

dds2 <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~ cr_group)
dds2 <- dds2[rowSums(counts(dds2) >= 10) >= 10, ]
dds2 <- DESeq(dds2)
res_cr <- results(dds2, contrast = c("cr_group", "High", "Low"))
deg_cr_tab <- get_degs(res_cr)
deg_cr <- rownames(deg_cr_tab)
message("High vs Low CR DEGs: ", length(deg_cr), "  up=", sum(deg_cr_tab$log2FoldChange > 0),
        " down=", sum(deg_cr_tab$log2FoldChange < 0), "   (paper: 935; 167 up / 768 down)")
## ============================================================================
## STEP 5. WGCNA - gene modules correlated with DR and CR score
## ============================================================================
enableWGCNAThreads(nThreads = max(1, parallel::detectCores() - 1))

mad_v    <- apply(expr, 1, mad)
top      <- names(sort(mad_v, decreasing = TRUE))[seq_len(min(N_WGCNA_GENES, nrow(expr)))]
datExpr  <- t(expr[top, ])                                    # samples x genes
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

datTraits <- data.frame(group = as.numeric(coldata[rownames(datExpr), "group"] == "DR"),
                        CRRGs = coldata[rownames(datExpr), "cr_score"],
                        row.names = rownames(datExpr))

# 5a. (sample clustering tree is drawn in Step 13)

# 5b. Soft-thresholding power (scale-free topology), signed network
sft <- pickSoftThreshold(datExpr, powerVector = 1:20, networkType = "signed", verbose = 0)
power <- sft$powerEstimate
if (is.na(power)) power <- 14        # WGCNA FAQ default for signed networks, n > 40
message("Soft-threshold power chosen: ", power)

# 5c. Network + modules (dynamic tree cut; similar modules merged at height 0.25)
cor <- WGCNA::cor                     # known WGCNA quirk: use its own cor()
net <- blockwiseModules(datExpr, power = power, networkType = "signed", TOMType = "signed",
                        minModuleSize = 30, mergeCutHeight = 0.25, numericLabels = FALSE,
                        maxBlockSize = ncol(datExpr), saveTOMs = FALSE, verbose = 0)
cor <- stats::cor
moduleColors <- net$colors
message("Modules found (incl. grey = unassigned): ", length(unique(moduleColors)),
        "   (paper: 30)")


# 5d. Module-trait relationships (Fig 3B)
MEs <- orderMEs(net$MEs)
mt_cor <- WGCNA::cor(MEs, datTraits, use = "p")
mt_p   <- corPvalueStudent(mt_cor, nrow(datExpr))
mt_out <- data.frame(module = rownames(mt_cor), cor_group = mt_cor[, "group"],
                     p_group = mt_p[, "group"], cor_CR = mt_cor[, "CRRGs"], p_CR = mt_p[, "CRRGs"])
write.csv(mt_out, "results/WGCNA_module_trait.csv", row.names = FALSE)
print(mt_out[order(mt_out$p_group), ])

# 5e. Choose key modules.
# Paper picked green, magenta, royalblue, steelblue (colours are NOT reproducible
# across runs/data subsets). Rule used in the paper's table: module significantly
# correlated with the DR group (p < 0.05). Review mt_out and edit sel_modules if needed.
sel_modules <- sub("^ME", "", mt_out$module[mt_out$p_group < 0.05 & mt_out$module != "MEgrey"])
message("Key modules: ", paste(sel_modules, collapse = ", "))
wgcna_genes <- names(moduleColors)[moduleColors %in% sel_modules]
message("Genes in key modules: ", length(wgcna_genes), "   (paper: 3414)")

# (module membership vs gene significance is drawn in Step 13)

## ============================================================================
## STEP 6. INTERSECTION -> circadian-rhythm-related genes in DR (CRRGs)
## ============================================================================
core <- Reduce(intersect, list(wgcna_genes, deg_dr, deg_cr))
message("Overlapping genes (", length(core), "): ", paste(core, collapse = ", "))
message("Paper: COL6A3 DAPL1 GPC4 ID1 IGFBP2 IGHG4 KLHDC7A SERTM2 LINC02679 RPL26P30 MYL6P4")
write.csv(data.frame(gene = core), "results/overlap_genes.csv", row.names = FALSE)

# Venn-style counts (Fig 4A)
cat("WGCNA only:", length(setdiff(wgcna_genes, union(deg_dr, deg_cr))),
    "| DR-DEG only:", length(setdiff(deg_dr, union(wgcna_genes, deg_cr))),
    "| CR-DEG only:", length(setdiff(deg_cr, union(wgcna_genes, deg_dr))),
    "| all three:", length(core), "\n")

## ============================================================================
## STEP 7. GO ENRICHMENT OF THE OVERLAP GENES  (molecular function)
## ============================================================================
# Terms in the paper (death domain binding, IGF-I binding, proteasome binding)
# are GO Molecular Function terms. Default universe = all annotated genes.
ego <- enrichGO(gene = core, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "MF",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
  print(as.data.frame(ego)[, c("Description", "GeneRatio", "Count", "p.adjust", "geneID")])
  write.csv(as.data.frame(ego), "results/GO_MF_overlap_genes.csv", row.names = FALSE)
} else message("No significant GO MF terms.")

## ============================================================================
## STEP 8. PROTEIN/GENE INTERACTION NETWORK  (GeneMANIA - done outside R)
## ============================================================================
# GeneMANIA has no maintained R API. Either:
#  (a) genemania.org -> Homo sapiens -> paste the genes below -> "max resulting genes" = 20
#  (b) Cytoscape -> GeneMANIA app, same settings.
cat("\nPaste into GeneMANIA:\n", paste(core, collapse = "\n"), "\n")
# Note: pseudogenes/lncRNAs (RPL26P30, MYL6P4, LINC02679) are not in GeneMANIA.

## ============================================================================
## STEP 9. LASSO -> final KEY genes
## ============================================================================
message("Overlap genes entering LASSO: ", length(core), " -> ", paste(core, collapse = ", "))
stopifnot(length(core) >= 2)                 # glmnet needs at least 2 predictors

x <- t(expr[core, , drop = FALSE])
y <- coldata[rownames(x), "group"]           # factor: Normal / DR

pick_genes <- function(fit) {
  cf <- as.matrix(coef(fit, s = "lambda.min"))
  setdiff(rownames(cf)[cf[, 1] != 0], "(Intercept)")
}
cvfit <- cv.glmnet(x, y, family = "binomial", alpha = 1, type.measure = "class", nfolds = 10)
lasso_genes <- pick_genes(cvfit)
if (length(lasso_genes) == 0) {
  message("Class-error LASSO kept 0 genes; retrying with deviance as the error measure")
  cvfit <- cv.glmnet(x, y, family = "binomial", alpha = 1, type.measure = "deviance", nfolds = 10)
  lasso_genes <- pick_genes(cvfit)
}
if (length(lasso_genes) == 0) {
  warning("LASSO kept no genes; keeping all overlap genes instead")
  lasso_genes <- core
}
message("LASSO kept ", length(lasso_genes), "/", length(core), " genes: ",
        paste(lasso_genes, collapse = ", "), "   (paper: 10 of 11)")

# DR vs Normal expression test for the retained genes
test_tab <- do.call(rbind, lapply(lasso_genes, function(g) {
  v <- expr[g, rownames(x)]
  data.frame(gene = g, p_wilcox = wilcox.test(v ~ y)$p.value,
             mean_DR_minus_Normal = mean(v[y == "DR"]) - mean(v[y == "Normal"]))
}))
stopifnot(!is.null(test_tab))
test_tab$p_adj_BH <- p.adjust(test_tab$p_wilcox, "BH")
print(test_tab[order(test_tab$p_wilcox), ])
write.csv(test_tab, "results/lasso_genes_DR_vs_Normal_tests.csv", row.names = FALSE)

key_genes <- test_tab$gene[test_tab$p_wilcox < 0.05]
if (length(key_genes) == 0) {
  warning("No LASSO gene has p < 0.05; using the 6 with the smallest p-values instead")
  key_genes <- head(test_tab$gene[order(test_tab$p_wilcox)], 6)
}
message("KEY genes (", length(key_genes), "): ", paste(key_genes, collapse = ", "),
        "   (paper: COL6A3 IGFBP2 IGHG4 KLHDC7A RPL26P30 MYL6P4)")

## ============================================================================
## STEP 10. GSEA (Hallmark gene sets)
## ============================================================================
# Genes ranked by the DESeq2 Wald statistic (DR vs Normal), all tested genes.
ranks <- res_dr$stat; names(ranks) <- rownames(res_dr)
ranks <- sort(ranks[!is.na(ranks)], decreasing = TRUE)
hall  <- msigdbr(species = "Homo sapiens", collection = "H")[, c("gs_name", "gene_symbol")]
gsea  <- GSEA(ranks, TERM2GENE = hall, pvalueCutoff = 0.05, eps = 0, seed = TRUE, verbose = FALSE)
print(as.data.frame(gsea)[, c("ID", "NES", "pvalue", "p.adjust")])
write.csv(as.data.frame(gsea), "results/GSEA_hallmark.csv", row.names = FALSE)

## ============================================================================
## STEP 11. IMMUNE INFILTRATION (ssGSEA, 24 immune cell types) + CORRELATIONS
## ============================================================================
# The 24 cell types in the paper's Fig 6 (aDC, B cells, CD8 T cells, Cytotoxic
# cells, DC, Eosinophils, iDC, Macrophages, Mast cells, Neutrophils, NK CD56bright,
# NK CD56dim, NK cells, pDC, T cells, T helper, Tcm, Tem, TFH, Tgd, Th1, Th17,
# Th2, TReg) are the Bindea et al. 2013 (Immunity 39:782) signatures. The paper
# does not state its source, so this is an inference. Get the gene lists from that
# paper's supplementary table and save as a GMT (one cell type per line:
# name <TAB> description <TAB> gene1 <TAB> gene2 ...) at IMMUNE_GMT.
if (!file.exists(IMMUNE_GMT)) {
  message("Immune-signature file not found; trying to build it from the ConsensusTME package (Bindea signatures) ...")
  tryCatch({
    if (!requireNamespace("ConsensusTME", quietly = TRUE)) {
      if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
      remotes::install_github("cansysbio/ConsensusTME", upgrade = "never")
    }
    sig <- ConsensusTME::methodSignatures$Bindea
    message("Immune cell types found: ", paste(names(sig), collapse = ", "))
    lines <- vapply(names(sig), function(n)
      paste(c(gsub(" ", "_", n), "Bindea", sig[[n]]), collapse = "\t"), character(1))
    writeLines(lines, IMMUNE_GMT)
  }, error = function(e) message("Could not build the immune file automatically: ", conditionMessage(e)))
}
if (!file.exists(IMMUNE_GMT)) {
  message("Immune-signature file not found: ", IMMUNE_GMT, "  -> skipping Step 11.")
} else {
  gmt <- clusterProfiler::read.gmt(IMMUNE_GMT)
  imm_list <- split(gmt$gene, gmt$term)
  imm_list <- lapply(imm_list, function(g) intersect(g, rownames(expr)))
  sp  <- ssgseaParam(exprData = expr, geneSets = imm_list, normalize = TRUE)
  imm <- gsva(sp)                                          # cell types x samples
  imm <- imm[, colnames(expr)]

  imm_test <- do.call(rbind, lapply(rownames(imm), function(ct)
    data.frame(cell = ct, p = wilcox.test(imm[ct, ] ~ coldata$group)$p.value)))
  imm_test$p_adj_BH <- p.adjust(imm_test$p, "BH")
  print(imm_test[order(imm_test$p), ])
  write.csv(imm_test, "results/immune_cells_DR_vs_Normal.csv", row.names = FALSE)

  kg <- intersect(key_genes, rownames(expr))
  cor_mat <- p_mat <- matrix(NA, length(kg), nrow(imm), dimnames = list(kg, rownames(imm)))
  for (g in kg) for (ct in rownames(imm)) {
    ct_res <- suppressWarnings(cor.test(expr[g, ], imm[ct, ], method = "spearman"))
    cor_mat[g, ct] <- ct_res$estimate; p_mat[g, ct] <- ct_res$p.value
  }
  write.csv(cor_mat, "results/keygene_immune_spearman_rho.csv")
  write.csv(p_mat,   "results/keygene_immune_spearman_p.csv")
}

## ============================================================================
## STEP 12. DRUG / CHEMICAL PREDICTION (Comparative Toxicogenomics Database)
## ============================================================================
ctd_file <- "data/CTD_chem_gene_ixns.csv.gz"
if (!file.exists(ctd_file))
  download.file("https://ctdbase.org/reports/CTD_chem_gene_ixns.csv.gz", ctd_file, mode = "wb")
ln  <- readLines(gzfile(ctd_file))
hdr <- strsplit(sub("^# ", "", ln[grep("^# ChemicalName", ln)[1]]), ",")[[1]]
ctd <- fread(text = ln[!startsWith(ln, "#")], header = FALSE, sep = ",", quote = "\"")
setnames(ctd, hdr)
rm(ln)
ctd <- ctd[GeneSymbol %in% key_genes & Organism == "Homo sapiens"]

chem_summary <- ctd[, .(n_key_genes = uniqueN(GeneSymbol),
                        genes = paste(sort(unique(GeneSymbol)), collapse = ";"),
                        n_interactions = .N), by = ChemicalName][order(-n_key_genes, -n_interactions)]
print(head(chem_summary, 30))
print(chem_summary[ChemicalName %in% c("Resveratrol", "Vitamin E", "Streptozocin", "Sulindac")])
fwrite(chem_summary, "results/CTD_chemicals_for_key_genes.csv")

# Edge list for Cytoscape (source = chemical, target = gene)
edges <- unique(ctd[, .(source = ChemicalName, target = GeneSymbol,
                        effect = fifelse(grepl("increases\\^expression", InteractionActions), "stimulatory",
                                 fifelse(grepl("decreases\\^expression", InteractionActions), "inhibitory", "other")))])
fwrite(edges, "results/CTD_network_edges_for_Cytoscape.csv")

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")

## ============================================================================
## STEP 13. FIGURES (full names, colour-blind-safe) AND SUMMARY FILE
## ============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(pheatmap); library(grid) })
## ---- Check that the pipeline objects exist --------------------------------
needed <- c("res_dr", "res_cr", "expr", "coldata", "deg_dr", "deg_cr", "datExpr",
            "datTraits", "moduleColors", "sel_modules", "net", "sft", "power",
            "mt_cor", "mt_p", "MEs", "wgcna_genes", "core", "cvfit", "lasso_genes",
            "test_tab", "key_genes", "gsea", "P_CUT", "LFC_CUT", "ego")
absent <- needed[!vapply(needed, exists, logical(1))]
if (length(absent) > 0)
  stop("These objects are missing: ", paste(absent, collapse = ", "),
       "\nRun the pipeline (ver1.R) steps 0-10 first, in this same R session.")

OUT <- file.path(MANIT, "figures_improved")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- 1. Shared style --------------------------------------------------------
COL_HIGHER <- "#D55E00"; COL_LOWER <- "#0072B2"; COL_NONE <- "grey70"
LEVEL_NORMAL <- "Normal retina"; LEVEL_DR <- "Diabetic retinopathy"
GROUP_COLOURS <- setNames(c(COL_LOWER, COL_HIGHER), c(LEVEL_NORMAL, LEVEL_DR))
CIRC_COLOURS  <- c("Low circadian rhythm score" = "#56B4E9", "High circadian rhythm score" = "#E69F00")

pretty_group <- function(g) factor(ifelse(as.character(g) == "DR", LEVEL_DR, LEVEL_NORMAL),
                                   levels = c(LEVEL_NORMAL, LEVEL_DR))
theme_clear <- function(base = 13) {
  th <- theme_bw(base_size = base) +
    theme(plot.title.position = "plot", plot.caption.position = "plot",
          plot.title = element_text(face = "bold", size = base + 1, hjust = 0.5),   # title: smaller, centred
          plot.subtitle = element_text(colour = "grey25", hjust = 0, margin = margin(b = 10)),  # subtitle: left
          legend.justification = "left",
          plot.caption = element_text(colour = "grey30", hjust = 0, size = base - 3,
                                      margin = margin(t = 12)),
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"),
          legend.title = element_text(face = "bold", hjust = 0),                    # legend heading: left
          plot.margin = margin(15, 20, 15, 15))
  if (utils::packageVersion("ggplot2") < "3.5.0") th <- th + theme(legend.title.align = 0)
  th
}
save_gg <- function(p, name, w, h)
  ggsave(file.path(OUT, name), p, width = w, height = h, dpi = 300, bg = "white")


# Text wrapping so titles never run off the figure (width = figure width in inches)
wrap_keep <- function(x, n) {
  if (is.null(x)) return(NULL)
  paste(vapply(strsplit(x, "\n", fixed = TRUE)[[1]],
               function(s) paste(strwrap(s, n), collapse = "\n"), character(1)), collapse = "\n")
}
labs_w <- function(w, title = NULL, subtitle = NULL, caption = NULL, ...)
  labs(title = wrap_keep(title, floor((w - 0.8) * 8)), subtitle = wrap_keep(subtitle, floor((w - 0.8) * 11)),
       caption = wrap_keep(caption, floor((w - 0.8) * 14)), ...)

# one failing figure must not stop the others
safely <- function(label, code) {
  tryCatch({ force(code); message("OK      ", label) },
           error = function(e) message("FAILED  ", label, "  ->  ", conditionMessage(e)))
}

# Full names for the immune cell types and Hallmark pathways
immune_names <- c(adc = "Activated dendritic cells", idc = "Immature dendritic cells",
  pdc = "Plasmacytoid dendritic cells", dc = "Dendritic cells", tem = "T effector memory cells",
  tcm = "T central memory cells", tfh = "T follicular helper cells", tgd = "Gamma delta T cells",
  th1 = "T helper 1 cells", th2 = "T helper 2 cells", th17 = "T helper 17 cells",
  treg = "Regulatory T cells", nk = "Natural killer cells",
  `nk cells` = "Natural killer cells", `nk cd56bright cells` = "Natural killer CD56 bright cells",
  `nk cd56dim cells` = "Natural killer CD56 dim cells", `cd8 t cells` = "CD8 T cells",
  `t helper cells` = "T helper cells", `t cells` = "T cells", `b cells` = "B cells",
  `cytotoxic cells` = "Cytotoxic cells", eosinophils = "Eosinophils", macrophages = "Macrophages",
  `mast cells` = "Mast cells", neutrophils = "Neutrophils",
  `adc cells` = "Activated dendritic cells", `idc cells` = "Immature dendritic cells",
  `pdc cells` = "Plasmacytoid dendritic cells", `dc cells` = "Dendritic cells",
  `tem cells` = "T effector memory cells", `tcm cells` = "T central memory cells",
  `tfh cells` = "T follicular helper cells", `tgd cells` = "Gamma delta T cells",
  `th1 cells` = "T helper 1 cells", `th2 cells` = "T helper 2 cells",
  `th17 cells` = "T helper 17 cells", `treg cells` = "Regulatory T cells")
pretty_cell <- function(x) {
  key <- tolower(gsub("_", " ", x))
  out <- ifelse(key %in% names(immune_names), immune_names[key], gsub("_", " ", x))
  unname(out)
}
hallmark_words <- c(tnfa = "TNF-alpha", nfkb = "NF-kappa B", il6 = "interleukin 6",
  il2 = "interleukin 2", jak = "JAK", stat3 = "STAT3", stat5 = "STAT5", kras = "KRAS",
  mtorc1 = "mTORC1", p53 = "p53", e2f = "E2F", g2m = "G2/M", myc = "MYC", v1 = "(version 1)",
  v2 = "(version 2)", uv = "ultraviolet", dna = "DNA", pi3k = "PI3K", akt = "AKT",
  mtor = "mTOR", tgf = "TGF", wnt = "WNT", up = "(upregulated)", dn = "(downregulated)",
  `if` = "if")
pretty_pathway <- function(id) vapply(id, function(s) {
  tok <- strsplit(tolower(sub("^HALLMARK_", "", s)), "_")[[1]]
  first_special <- tok[1] %in% names(hallmark_words)
  tok <- ifelse(tok %in% names(hallmark_words), hallmark_words[tok], tok)
  res <- paste(tok, collapse = " ")
  if (!grepl("^(mT|p5)", res)) res <- paste0(toupper(substring(res, 1, 1)), substring(res, 2))
  res
}, character(1), USE.NAMES = FALSE)
cap_p <- function(p) ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3)))
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))

## ============================================================================
## FIGURE 0: principal component analysis (PCA) of the samples
## ============================================================================
# PCA shrinks the 500 most variable genes into a few axes (principal components)
# and shows each sample as one dot. Dots that are close together have similar
# overall gene expression. It is a quality check: do the groups separate, and
# is something else (tissue region, outliers) dominating?
safely("Principal component analysis", {
  top_var <- names(sort(apply(expr, 1, var), decreasing = TRUE))[seq_len(min(500, nrow(expr)))]
  pc <- prcomp(t(expr[top_var, ]), center = TRUE, scale. = FALSE)
  pc_var <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  sm <- rownames(pc$x)
  site_ok <- "site" %in% colnames(coldata) && any(!is.na(coldata[sm, "site"]))
  scores <- data.frame(sample = sm, PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC3 = pc$x[, 3],
                       group = pretty_group(coldata[sm, "group"]),
                       circadian = factor(ifelse(coldata[sm, "cr_group"] == "High", "High circadian rhythm score",
                                                 "Low circadian rhythm score"),
                                          levels = c("Low circadian rhythm score", "High circadian rhythm score")),
                       site = if (site_ok) coldata[sm, "site"] else NA_character_)
  dir.create(file.path(MANIT, "results"), showWarnings = FALSE)
  write.csv(scores, file.path(MANIT, "results", "PCA_sample_coordinates.csv"), row.names = FALSE)
  xl <- sprintf("Principal component 1  (%.1f%% of the variation)", pc_var[1])
  yl <- sprintf("Principal component 2  (%.1f%% of the variation)", pc_var[2])

  p <- ggplot(scores, aes(PC1, PC2, colour = group, shape = circadian)) +
    stat_ellipse(aes(group = group), type = "norm", level = 0.95, linetype = "dashed", show.legend = FALSE) +
    geom_point(size = 3, alpha = 0.85) +
    scale_colour_manual(values = GROUP_COLOURS, name = "Sample group") +
    scale_shape_manual(values = c(16, 17), name = "Circadian rhythm score") +
    labs_w(10, title = "Principal component analysis of the retina samples",
           subtitle = "Each dot is one sample, positioned by its overall gene expression (500 most variable genes)",
           x = xl, y = yl,
           caption = "Dots close together have similar gene expression. Dashed ellipses contain about 95% of each sample group.") +
    theme_clear() + theme(legend.position = "right")
  save_gg(p, "Figure_0a_PCA_by_disease_group.png", 10, 7.5)

  if (site_ok) {
    p2 <- ggplot(scores, aes(PC1, PC2, colour = site, shape = group)) +
      geom_point(size = 3, alpha = 0.85) +
      scale_colour_manual(values = c(Macula = "#009E73", Periphery = "#CC79A7"), name = "Tissue region") +
      scale_shape_manual(values = c(16, 17), name = "Sample group") +
      labs_w(10, title = "Principal component analysis coloured by retinal region",
             subtitle = "Checks whether macula and periphery samples separate more strongly than disease groups",
             x = xl, y = yl,
             caption = "If regions separate clearly, region may influence the results; the paper did not adjust for it.") +
      theme_clear() + theme(legend.position = "right")
    save_gg(p2, "Figure_0b_PCA_by_retinal_region.png", 10, 7.5)
  }
  sc <- data.frame(pc = factor(paste0("PC", 1:10), levels = paste0("PC", 1:10)), var = pc_var[1:10])
  p3 <- ggplot(sc, aes(pc, var)) + geom_col(fill = "grey45", width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%", var)), vjust = -0.4, size = 3.8) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs_w(8, title = "Variation explained by each principal component",
           subtitle = "First ten components", x = "Principal component", y = "Share of total variation (%)") +
    theme_clear()
  save_gg(p3, "Figure_0c_PCA_variation_explained.png", 8, 5.5)
})

## ============================================================================
## FIGURE 1 + 3: volcano plots
## ============================================================================
make_volcano <- function(res, title, subtitle, higher_name, lower_name, n_label = 12) {
  df <- as.data.frame(res); df$gene <- rownames(df); df <- df[!is.na(df$pvalue), ]
  up   <- df$pvalue < P_CUT & df$log2FoldChange >  LFC_CUT
  down <- df$pvalue < P_CUT & df$log2FoldChange < -LFC_CUT
  lv <- c(sprintf("Higher in %s (%d genes)", higher_name, sum(up)),
          sprintf("Lower in %s (%d genes)",  higher_name, sum(down)),
          sprintf("Not significant (%d genes)", sum(!up & !down)))
  df$status <- factor(ifelse(up, lv[1], ifelse(down, lv[2], lv[3])), levels = lv)
  lab <- df[up | down, ]; lab <- head(lab[order(lab$pvalue), ], n_label)
  p <- ggplot(df, aes(log2FoldChange, -log10(pvalue), colour = status)) +
    geom_point(size = 1.2, alpha = 0.6) +
    scale_colour_manual(values = setNames(c(COL_HIGHER, COL_LOWER, COL_NONE), lv), name = "Gene expression level") +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(P_CUT), linetype = "dashed", colour = "grey40") +
    labs_w(9, title = title, subtitle = subtitle,
         x = sprintf("Log2 fold change  (positive = higher in %s)", higher_name),
         y = "-Log10 p-value  (higher = stronger statistical evidence)",
         caption = sprintf("Each dot is one gene. Dashed lines: unadjusted p-value = %s and absolute log2 fold change = %s.\nLabelled genes are the %d with the smallest p-values.",
                           P_CUT, LFC_CUT, n_label)) +
    theme_clear() + theme(legend.position = "bottom", legend.direction = "vertical")
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(data = lab, aes(label = gene), colour = "black", size = 3.3,
                                      max.overlaps = 50, box.padding = 0.4, show.legend = FALSE)
  } else p <- p + geom_text(data = lab, aes(label = gene), colour = "black", size = 3,
                            check_overlap = TRUE, vjust = -0.6, show.legend = FALSE)
  p
}
safely("Volcano: diabetic retinopathy vs normal", save_gg(
  make_volcano(res_dr, "Genes that differ between diabetic retinopathy and normal retina",
               sprintf("Differential expression analysis of %d diabetic retinopathy and %d normal retina samples",
                       sum(coldata$group == "DR"), sum(coldata$group == "Normal")),
               "diabetic retinopathy", "normal retina"),
  "Figure_1_volcano_diabetic_retinopathy_vs_normal.png", 9, 8))
safely("Volcano: high vs low circadian score", save_gg(
  make_volcano(res_cr, "Genes that differ between high and low circadian rhythm score samples",
               sprintf("Samples split at the median circadian rhythm gene set score (%d high, %d low)",
                       sum(coldata$cr_group == "High"), sum(coldata$cr_group == "Low")),
               "high circadian score samples", "low circadian score samples"),
  "Figure_3_volcano_high_vs_low_circadian_score.png", 9, 8))

## ============================================================================
## FIGURE 2 + 4: heatmaps
## ============================================================================
make_heatmap <- function(genes, file, title, with_circadian_bar = TRUE) {
  genes <- intersect(genes, rownames(expr))
  m <- t(scale(t(expr[genes, , drop = FALSE]))); m <- pmax(pmin(m, 3), -3)
  ann <- data.frame(`Sample group` = pretty_group(coldata[colnames(m), "group"]),
                    `Circadian rhythm score` = coldata[colnames(m), "cr_score"],
                    check.names = FALSE, row.names = colnames(m))
  ann_cols <- list(`Sample group` = GROUP_COLOURS,
                   `Circadian rhythm score` = colorRampPalette(c("white", "#E69F00"))(50))
  if (!with_circadian_bar) { ann <- ann[, 1, drop = FALSE]; ann_cols <- ann_cols[1] }
  png(file.path(OUT, file), width = 10, height = 8, units = "in", res = 300)
  tryCatch(
    pheatmap(m, color = colorRampPalette(c(COL_LOWER, "white", COL_HIGHER))(100),
             breaks = seq(-3, 3, length.out = 101),
             annotation_col = ann, annotation_colors = ann_cols,
             show_rownames = FALSE, show_colnames = FALSE,
             clustering_method = "ward.D2", border_color = NA, fontsize = 12,
             fontsize_main = 12,
             main = sprintf("%s\n%d genes (rows) x %d retina samples (columns)\nColour: expression relative to each gene's average (z-score)\nBlue = lower than average, orange = higher than average",
                            title, nrow(m), ncol(m))),
    finally = dev.off())
}
safely("Heatmap: diabetic retinopathy vs normal",
       make_heatmap(deg_dr, "Figure_2_heatmap_diabetic_retinopathy_vs_normal.png",
                    "Differentially expressed genes: diabetic retinopathy vs normal retina"))
safely("Heatmap: high vs low circadian score",
       make_heatmap(deg_cr, "Figure_4_heatmap_high_vs_low_circadian_score.png",
                    "Differentially expressed genes: high vs low circadian rhythm score"))

## ============================================================================
## FIGURE 5-8: WGCNA (weighted gene co-expression network analysis)
## ============================================================================
# 5. Sample dendrogram and trait heatmap (white = low value, red = high value)
safely("Sample dendrogram and trait heatmap", {
  hc <- hclust(dist(datExpr), "average")
  trait_df <- data.frame(`Diabetic retinopathy status` = datTraits$group,
                         `Circadian rhythm gene set score` = datTraits$CRRGs, check.names = FALSE)
  red_scale <- colorRampPalette(c("white", "red"))(100)
  trait_cols <- WGCNA::numbers2colors(trait_df, signed = FALSE, colors = red_scale)
  png(file.path(OUT, "Figure_5_sample_dendrogram_and_trait_heatmap.png"), width = 15, height = 8, units = "in", res = 300)
  tryCatch({
    WGCNA::plotDendroAndColors(hc, trait_cols, groupLabels = names(trait_df), cex.dendroLabels = 0.65,
      hang = 0.03, cex.colorLabels = 1, cex.main = 1.2, marAll = c(1, 14, 4, 6),
      main = "Sample dendrogram and trait heatmap\n(diabetic retinopathy status: white = normal retina, red = diabetic retinopathy)")
    # colour key for the circadian rhythm gene set score
    rng <- range(datTraits$CRRGs)
    layout(1)
    par(fig = c(0.915, 0.985, 0.04, 0.30), new = TRUE, mar = c(1, 0.5, 3.5, 2.5))
    image(x = 1, y = seq(rng[1], rng[2], length.out = 100), z = matrix(seq(rng[1], rng[2], length.out = 100), nrow = 1),
          col = red_scale, axes = FALSE, xlab = "", ylab = "")
    axis(4, las = 1, cex.axis = 0.8); box()
    mtext("Circadian rhythm\ngene set score", side = 3, line = 0.3, cex = 0.8, adj = 0)
  }, finally = dev.off())
})

# 6. Soft-threshold choice
safely("Soft-threshold selection", {
  fi <- sft$fitIndices
  fit_r2 <- -sign(fi$slope) * fi$SFT.R.sq
  png(file.path(OUT, "Figure_6_soft_threshold_power_selection.png"), width = 12, height = 5.5, units = "in", res = 300)
  tryCatch({
    par(mfrow = c(1, 2), mar = c(5, 5.5, 4, 1.5))
    plot(fi$Power, fit_r2, type = "b", pch = 19, col = "grey30", cex.lab = 1.2,
         xlab = "Soft-thresholding power", ylab = "Scale-free network fit (R squared)",
         main = "Does the network look scale-free?\n(higher is better; target is above 0.85)")
    abline(h = 0.85, col = COL_HIGHER, lty = 2); abline(v = power, col = COL_LOWER, lty = 3, lwd = 2)
    legend("bottomright", bty = "n", lty = c(2, 3), lwd = c(1, 2), col = c(COL_HIGHER, COL_LOWER),
           legend = c("Target fit = 0.85", paste("Chosen power =", power)))
    plot(fi$Power, fi$mean.k., type = "b", pch = 19, col = "grey30", cex.lab = 1.2,
         xlab = "Soft-thresholding power", ylab = "Mean number of connections per gene",
         main = "How connected is the network?\n(falls as the power rises)")
    abline(v = power, col = COL_LOWER, lty = 3, lwd = 2)
  }, finally = dev.off())
})

# 7. Gene clustering tree with module colours + module sizes
safely("Gene clustering tree with modules", {
  png(file.path(OUT, "Figure_7_gene_clustering_tree_with_modules.png"), width = 12, height = 6.5, units = "in", res = 300)
  tryCatch({
    WGCNA::plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
      groupLabels = "Co-expression module", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
      main = "Gene clustering tree: each coloured band is one co-expression module\n(genes in the same module rise and fall together across samples)",
      cex.colorLabels = 0.9, cex.main = 1.1, marAll = c(1, 11, 4, 1))
  }, finally = dev.off())
})
safely("Module sizes", {
  tb <- as.data.frame(table(moduleColors), stringsAsFactors = FALSE); names(tb) <- c("module", "genes")
  tb$label <- ifelse(tb$module %in% sel_modules, paste0(tools::toTitleCase(tb$module), "  (key module)"),
                     ifelse(tb$module == "grey", "Grey  (genes not assigned to any module)", tools::toTitleCase(tb$module)))
  tb <- tb[order(tb$genes), ]; tb$label <- factor(tb$label, levels = tb$label)
  p <- ggplot(tb, aes(genes, label, fill = module)) +
    geom_col(colour = "grey25", width = 0.75) + geom_text(aes(label = genes), hjust = -0.15, size = 4) +
    scale_fill_identity() + scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs_w(9, title = "Number of genes in each co-expression module",
         subtitle = "Bar colour is the module colour; key modules are those significantly linked to diabetic retinopathy",
         x = "Number of genes", y = NULL) + theme_clear()
  save_gg(p, "Figure_7b_module_sizes.png", 9, 5 + 0.2 * nrow(tb))
})

# 8. Module-trait relationship
safely("Module-trait heatmap", {
  df <- expand.grid(module = rownames(mt_cor), trait = colnames(mt_cor), stringsAsFactors = FALSE)
  df$r <- mapply(function(m, t) mt_cor[m, t], df$module, df$trait)
  df$p <- mapply(function(m, t) mt_p[m, t],  df$module, df$trait)
  df$trait <- factor(df$trait, levels = c("group", "CRRGs"),
                     labels = c("Diabetic retinopathy status\n(vs normal retina)", "Circadian rhythm\ngene set score"))
  df$name <- sub("^ME", "", df$module)
  n_in <- table(moduleColors)
  df$label_y <- sprintf("%s  (%d genes)", tools::toTitleCase(df$name), as.integer(n_in[df$name]))
  df$label_y <- factor(df$label_y, levels = unique(df$label_y[order(ave(df$r, df$module, FUN = function(z) z[1]))]))
  df$txt <- sprintf("r = %.2f\n%s%s", df$r, cap_p(df$p), star(df$p))
  lim <- max(0.6, max(abs(df$r)))
  p <- ggplot(df, aes(trait, label_y, fill = r)) + geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = txt, colour = abs(r) > 0.45 * lim), size = 3.6, lineheight = 0.95) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_fill_gradient2(low = COL_LOWER, mid = "white", high = COL_HIGHER, midpoint = 0, limits = c(-lim, lim),
                         name = "Pearson correlation\n(r)") +
    labs_w(10, title = "Which co-expression modules relate to diabetic retinopathy and to the circadian score?",
         subtitle = "Each module is summarised by its eigengene (the module's average expression pattern)",
         x = NULL, y = NULL,
         caption = "Orange = module activity rises with the trait; blue = it falls. * p < 0.05, ** p < 0.01 (unadjusted).") +
    theme_clear() + theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"))
  save_gg(p, "Figure_8_module_trait_relationships.png", 10, 2.5 + 0.55 * nrow(mt_cor))
})

# 8b. Module membership vs gene significance for the key modules
safely("Module membership vs gene significance", {
  MMm <- WGCNA::cor(datExpr, MEs, use = "p")
  rows <- list()
  for (m in sel_modules) {
    idx <- which(moduleColors == m)
    for (tr in c("group", "CRRGs")) {
      gs <- abs(as.numeric(WGCNA::cor(datExpr[, idx], datTraits[[tr]], use = "p")))
      mm <- abs(MMm[idx, paste0("ME", m)])
      r  <- cor(mm, gs, use = "complete.obs")
      lab <- sprintf("%s module\n%s\n(r = %.2f)", tools::toTitleCase(m),
                     ifelse(tr == "group", "Gene link to diabetic retinopathy", "Gene link to circadian score"), r)
      rows[[length(rows) + 1]] <- data.frame(mm = mm, gs = gs, panel = lab, colour = m)
    }
  }
  df <- do.call(rbind, rows); df$panel <- factor(df$panel, levels = unique(df$panel))
  p <- ggplot(df, aes(mm, gs, colour = colour)) + geom_point(size = 1.3, alpha = 0.6) +
    geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.7, formula = y ~ x) +
    scale_colour_identity() + facet_wrap(~panel, ncol = 2, scales = "free") +
    labs_w(11, title = "Genes most central to a module are also the most trait-related",
         subtitle = "Key modules only; each dot is one gene",
         x = "Module membership  (absolute correlation of the gene with its module's average pattern)",
         y = "Gene significance\n(absolute correlation of the gene with the trait)",
         caption = "r = correlation between module membership and gene significance across the module's genes. Black line = linear trend.") +
    theme_clear()
  save_gg(p, "Figure_8b_module_membership_vs_gene_significance.png", 11, max(7.5, 3.4 * length(sel_modules) + 2.5))
})

## ============================================================================
## FIGURE 9: Venn diagram of the three gene lists
## ============================================================================
safely("Venn diagram", {
  A <- wgcna_genes; B <- deg_dr; C <- deg_cr
  circ <- function(cx, cy, r = 1.6, id) { a <- seq(0, 2 * pi, length.out = 200)
    data.frame(x = cx + r * cos(a), y = cy + r * sin(a), set = id) }
  poly <- rbind(circ(-1, 0.6, id = "A"), circ(1, 0.6, id = "B"), circ(0, -1.1, id = "C"))
  cnt <- c(ao = length(setdiff(A, union(B, C))), bo = length(setdiff(B, union(A, C))),
           co = length(setdiff(C, union(A, B))), ab = length(setdiff(intersect(A, B), C)),
           ac = length(setdiff(intersect(A, C), B)), bc = length(setdiff(intersect(B, C), A)),
           abc = length(Reduce(intersect, list(A, B, C))))
  pos <- data.frame(x = c(-1.9, 1.9, 0, 0, -1.1, 1.1, 0), y = c(1.0, 1.0, -2.1, 1.6, -0.5, -0.5, 0.1),
                    n = cnt[c("ao", "bo", "co", "ab", "ac", "bc", "abc")])
  setcol <- c(A = "#009E73", B = COL_HIGHER, C = "#E69F00")
  p <- ggplot() +
    geom_polygon(data = poly, aes(x, y, group = set, fill = set), alpha = 0.35, colour = "grey25") +
    scale_fill_manual(values = setcol, guide = "none") +
    geom_text(data = pos, aes(x, y, label = n), size = 6, fontface = "bold") +
    annotate("text", -2.7, 2.7, label = sprintf("Genes in key co-expression\nmodules (n = %d)", length(A)), fontface = "bold", size = 4.2) +
    annotate("text",  2.7, 2.7, label = sprintf("Differentially expressed genes:\ndiabetic retinopathy vs normal\n(n = %d)", length(B)), fontface = "bold", size = 4.2) +
    annotate("text", 0, -3.5, label = sprintf("Differentially expressed genes:\nhigh vs low circadian score (n = %d)", length(C)), fontface = "bold", size = 4.2, vjust = 1) +
    coord_fixed(xlim = c(-4.6, 4.6), ylim = c(-4.5, 3.6)) +
    labs(title = "Genes shared by the three analyses",
         subtitle = sprintf("The centre number (%d) is the set of circadian-rhythm-related genes carried forward:\n%s",
                            cnt["abc"], paste(strwrap(paste(core, collapse = ", "), 95), collapse = "\n"))) +
    theme_void(base_size = 13) +
    theme(plot.title.position = "plot", plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
          plot.subtitle = element_text(colour = "grey25", hjust = 0),
          plot.margin = margin(15, 20, 15, 20))
  save_gg(p, "Figure_9_overlap_of_gene_lists.png", 10, 8)
})

## ============================================================================
## FIGURE 10: Gene Ontology enrichment
## ============================================================================
safely("Gene Ontology dot plot", {
  d <- as.data.frame(ego)
  if (nrow(d) == 0) stop("no significant Gene Ontology terms")
  d <- head(d[order(d$p.adjust), ], 10)
  d$ratio <- vapply(strsplit(d$GeneRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
  d$Description <- factor(d$Description, levels = rev(d$Description))
  p <- ggplot(d, aes(ratio, Description, size = Count, colour = p.adjust)) + geom_point() +
    scale_y_discrete(labels = scales::label_wrap(38)) +
    scale_size_continuous(name = "Number of overlap genes\nin the term", range = c(4, 9), breaks = function(l) unique(round(pretty(l)))) +
    scale_colour_viridis_c(name = "Adjusted p-value\n(darker = stronger)", option = "D", end = 0.85) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    labs_w(11, title = "Gene Ontology molecular functions of the overlap genes",
         subtitle = "Terms enriched among the genes shared by all three analyses",
         x = "Gene ratio  (overlap genes in the term / overlap genes with any annotation)", y = NULL,
         caption = "Adjusted p-value: Benjamini-Hochberg false discovery correction. Terms backed by one or two genes are weak evidence.") +
    theme_clear()
  save_gg(p, "Figure_10_gene_ontology_enrichment.png", 11, 3.5 + 0.45 * nrow(d))
})

## ============================================================================
## FIGURE 11: LASSO regression
## ============================================================================
safely("LASSO cross-validation", {
  loss_name <- tools::toTitleCase(cvfit$name[[1]])
  df <- data.frame(loglam = log(cvfit$lambda), err = cvfit$cvm, lo = cvfit$cvlo, hi = cvfit$cvup, kept = cvfit$nzero)
  p <- ggplot(df, aes(loglam, err)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_line(colour = COL_LOWER, linewidth = 1) + geom_point(colour = COL_LOWER, size = 1.5) +
    geom_vline(xintercept = log(cvfit$lambda.min), linetype = "dashed", colour = COL_HIGHER) +
    annotate("text", log(cvfit$lambda.min), max(df$hi), hjust = -0.05, vjust = 1, colour = COL_HIGHER,
             label = sprintf("Chosen penalty\n(%d genes kept)", sum(cvfit$nzero[cvfit$lambda == cvfit$lambda.min]))) +
    labs_w(9, title = "LASSO regression: choosing the penalty by cross-validation",
         subtitle = "Model predicts diabetic retinopathy vs normal retina from the overlap genes",
         x = "Log of the penalty strength (lambda)  -  larger penalty keeps fewer genes",
         y = paste0(loss_name, "\n(lower = better prediction)"),
         caption = "Line = average over 10 cross-validation folds; grey band = one standard error. Dashed line = penalty with lowest error.") +
    theme_clear()
  save_gg(p, "Figure_11a_lasso_cross_validation.png", 9, 6)
})
safely("LASSO coefficient paths", {
  b <- as.matrix(cvfit$glmnet.fit$beta)
  df <- data.frame(gene = rep(rownames(b), times = ncol(b)), loglam = rep(log(cvfit$glmnet.fit$lambda), each = nrow(b)),
                   coefficient = as.vector(b))
  df$kept <- df$gene %in% lasso_genes
  p <- ggplot(df, aes(loglam, coefficient, colour = gene, group = gene)) +
    geom_hline(yintercept = 0, colour = "grey60") + geom_line(linewidth = 0.9) +
    geom_vline(xintercept = log(cvfit$lambda.min), linetype = "dashed", colour = "black") +
    scale_colour_viridis_d(name = "Gene", option = "turbo") +
    labs_w(10, title = "LASSO regression: how each gene's weight shrinks as the penalty grows",
         subtitle = "Genes whose line stays away from zero at the dashed line are kept by the model",
         x = "Log of the penalty strength (lambda)  -  larger penalty keeps fewer genes",
         y = "Gene weight in the model\n(positive = predicts diabetic retinopathy)",
         caption = "Dashed line = penalty chosen by cross-validation. Expression was variance-stabilised before modelling.") +
    theme_clear()
  save_gg(p, "Figure_11b_lasso_coefficient_paths.png", 10, 6.5)
})

## ============================================================================
## FIGURE 12: expression of the LASSO-retained genes
## ============================================================================
safely("Key gene expression box plots", {
  tt <- test_tab[order(test_tab$p_wilcox), ]
  smp <- colnames(expr)
  long <- do.call(rbind, lapply(tt$gene, function(g) {
    i <- which(tt$gene == g)
    data.frame(gene_label = sprintf("%s\nWilcoxon %s%s", g, cap_p(tt$p_wilcox[i]), ifelse(g %in% key_genes, "\n(key gene)", "")),
               value = as.numeric(expr[g, smp]), group = pretty_group(coldata[smp, "group"]))
  }))
  long$gene_label <- factor(long$gene_label, levels = unique(long$gene_label))
  nc <- min(4, nlevels(long$gene_label)); nr <- ceiling(nlevels(long$gene_label) / nc)
  p <- ggplot(long, aes(group, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.55, width = 0.6) +
    geom_jitter(aes(colour = group), width = 0.15, size = 1.3, alpha = 0.7) +
    scale_fill_manual(values = GROUP_COLOURS, name = "Sample group") +
    scale_colour_manual(values = GROUP_COLOURS, guide = "none") +
    facet_wrap(~gene_label, scales = "free_y", ncol = nc) +
    labs_w(14, title = "Expression of the genes retained by the LASSO model",
         subtitle = "Normal retina vs diabetic retinopathy; each dot is one sample",
         x = NULL, y = "Variance-stabilised expression\n(log2-like scale; higher = more expressed)",
         caption = "Box = middle 50% of samples, line = median. p-values: Wilcoxon rank-sum test (unadjusted). Key genes have p < 0.05.") +
    theme_clear() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
  save_gg(p, "Figure_12_key_gene_expression.png", 3.2 * nc + 1.5, max(7.5, 3.8 * nr + 2.5))
})

## ============================================================================
## FIGURE 13: gene set enrichment analysis (Hallmark pathways)
## ============================================================================
safely("Pathway enrichment bar chart", {
  d <- as.data.frame(gsea); if (nrow(d) == 0) stop("no significant Hallmark pathways")
  d$name <- pretty_pathway(d$ID)
  d$direction <- ifelse(d$NES > 0, "Higher in diabetic retinopathy", "Higher in normal retina")
  d <- d[order(d$NES), ]; d$name <- factor(d$name, levels = d$name)
  p <- ggplot(d, aes(NES, name, fill = direction)) + geom_col(width = 0.75) +
    geom_text(aes(label = cap_p(p.adjust), hjust = ifelse(NES > 0, -0.08, 1.08)), size = 3.3) +
    scale_fill_manual(values = c(`Higher in diabetic retinopathy` = COL_HIGHER, `Higher in normal retina` = COL_LOWER), name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.2)) +
    labs_w(11, title = "Biological pathways that differ between diabetic retinopathy and normal retina",
         subtitle = "Gene set enrichment analysis with the Hallmark pathway collection",
         x = "Normalised enrichment score\n(positive = pathway genes tend to be higher in diabetic retinopathy)", y = NULL,
         caption = "Genes were ranked by their differential expression statistic. Printed value = adjusted p-value (Benjamini-Hochberg).") +
    theme_clear() + theme(legend.position = "bottom")
  save_gg(p, "Figure_13a_pathway_enrichment_scores.png", 11, 3 + 0.4 * nrow(d))
})
safely("Pathway enrichment curves", {
  g2 <- gsea; g2@result$Description <- pretty_pathway(g2@result$ID)
  k <- min(6, nrow(g2@result)); if (k == 0) stop("no significant Hallmark pathways")
  p <- enrichplot::gseaplot2(g2, geneSetID = seq_len(k), pvalue_table = FALSE, base_size = 13,
                             title = "Enrichment curves of the top pathways (running enrichment score along the ranked gene list)")
  ggsave(file.path(OUT, "Figure_13b_pathway_enrichment_curves.png"), p, width = 11, height = 8, dpi = 300, bg = "white")
})

## ============================================================================
## FIGURE 14: immune cells (only if Step 11 ran)
## ============================================================================
if (exists("imm") && exists("imm_test") && exists("cor_mat") && exists("p_mat")) {
  safely("Immune cell scores", {
    smp <- colnames(imm)
    long <- data.frame(cell = rep(rownames(imm), times = length(smp)), score = as.vector(imm),
                       group = rep(pretty_group(coldata[smp, "group"]), each = nrow(imm)))
    pv <- setNames(imm_test$p, imm_test$cell)
    long$label <- paste0(pretty_cell(long$cell), " ", star(pv[long$cell]))
    ord <- unique(long$label[order(pv[long$cell], decreasing = TRUE)])
    long$label <- factor(long$label, levels = ord)
    p <- ggplot(long, aes(score, label, fill = group)) +
      geom_boxplot(outlier.size = 0.7, alpha = 0.7, position = position_dodge(0.8), width = 0.7) +
      scale_fill_manual(values = GROUP_COLOURS, name = "Sample group") +
      labs_w(11, title = "Estimated immune cell abundance: diabetic retinopathy vs normal retina",
           subtitle = "Immune cell types ordered by strength of difference (strongest at the top)",
           x = "Immune cell enrichment score\n(single-sample gene set enrichment analysis; higher = more of that cell type)", y = NULL,
           caption = "* Wilcoxon p < 0.05, ** p < 0.01 (unadjusted). Cell signatures come from the file given in IMMUNE_GMT.") +
      theme_clear() + theme(legend.position = "bottom")
    save_gg(p, "Figure_14a_immune_cells_by_group.png", 11, 3 + 0.4 * nrow(imm))
  })
  safely("Gene-immune correlation heatmap", {
    df <- data.frame(gene = rep(rownames(cor_mat), times = ncol(cor_mat)),
                     cell = rep(colnames(cor_mat), each = nrow(cor_mat)),
                     rho = as.vector(cor_mat), p = as.vector(p_mat))
    df$cell <- factor(pretty_cell(df$cell), levels = unique(pretty_cell(colnames(cor_mat))))
    df$gene <- factor(df$gene, levels = rev(rownames(cor_mat)))
    p <- ggplot(df, aes(cell, gene, fill = rho)) + geom_tile(colour = "white", linewidth = 0.8) +
      geom_text(aes(label = star(p)), size = 6, vjust = 0.75) +
      scale_fill_gradient2(low = COL_LOWER, mid = "white", high = COL_HIGHER, limits = c(-1, 1),
                           name = "Spearman correlation\n(rho)") +
      labs_w(14, title = "Key gene expression vs estimated immune cell abundance",
           subtitle = "Orange = the gene and the cell type rise together across samples; blue = they move in opposite directions",
           x = NULL, y = NULL, caption = "* p < 0.05, ** p < 0.01 (unadjusted Spearman correlation test).") +
      theme_clear() + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
    save_gg(p, "Figure_14b_key_gene_immune_correlation.png", 4 + 0.45 * ncol(cor_mat), 3 + 0.5 * nrow(cor_mat))
  })
} else message("SKIPPED immune figures (Step 11 has not produced imm / imm_test / cor_mat / p_mat).")

## ============================================================================
## FIGURE 15: chemicals linked to the key genes (Comparative Toxicogenomics Database)
## ============================================================================
if (exists("chem_summary")) safely("Chemical bar chart", {
  d <- as.data.frame(chem_summary); d <- head(d[order(-d$n_key_genes, -d$n_interactions), ], 15)
  d$ChemicalName <- factor(d$ChemicalName, levels = rev(d$ChemicalName))
  p <- ggplot(d, aes(n_key_genes, ChemicalName)) + geom_col(fill = "#009E73", width = 0.75) +
    geom_text(aes(label = paste0(n_interactions, " reports")), hjust = -0.1, size = 3.5) +
    scale_x_continuous(breaks = function(l) unique(round(pretty(l))), expand = expansion(mult = c(0, 0.25))) +
    labs_w(10, title = "Chemicals reported to change the expression of the key genes",
         subtitle = "Top 15 chemicals in the Comparative Toxicogenomics Database",
         x = "Number of key genes the chemical affects", y = NULL,
         caption = "These are literature-reported associations, not proof that a chemical treats diabetic retinopathy.") +
    theme_clear()
  save_gg(p, "Figure_15_chemicals_linked_to_key_genes.png", 10, 6.5)
})


## ============================================================================
## SUMMARY FILE for interpretation  ->  <Manit folder>/summary_for_interpretation.txt
## ============================================================================
safely("Summary text file", {
  sec <- function(title, code) c("", paste0("== ", title, " =="),
        tryCatch(capture.output(code), error = function(e) paste("(not available:", conditionMessage(e), ")")))
  out <- c("SUMMARY OF RESULTS (generated automatically)",
    sec("SAMPLE GROUPS", print(table(coldata$group))),
    sec("DIFFERENTIALLY EXPRESSED GENES", {
      cat("Diabetic retinopathy vs normal:", length(deg_dr), "genes (higher in DR:", sum(deg_dr_tab$log2FoldChange > 0),
          "| lower in DR:", sum(deg_dr_tab$log2FoldChange < 0), ")\n")
      cat("High vs low circadian score:", length(deg_cr), "genes (higher in high-score samples:", sum(deg_cr_tab$log2FoldChange > 0),
          "| lower:", sum(deg_cr_tab$log2FoldChange < 0), ")\n") }),
    sec("PCA: SHARE OF VARIATION EXPLAINED BY THE FIRST 5 COMPONENTS (%)", print(round(pc_var[1:5], 1))),
    sec("CIRCADIAN SCORE GROUPS BY DISEASE GROUP", print(table(DR_group = coldata$group, Circadian_group = coldata$cr_group))),
    sec("WGCNA MODULE-TRAIT TABLE", { print(mt_out[order(mt_out$p_group), ]); cat("Key modules:", sel_modules,
        "| genes in key modules:", length(wgcna_genes), "\n") }),
    sec("OVERLAP GENES (all three analyses)", print(core)),
    sec("GENE ONTOLOGY", print(as.data.frame(ego)[, c("Description", "GeneRatio", "Count", "p.adjust", "geneID")])),
    sec("LASSO / WILCOXON TABLE", print(test_tab[order(test_tab$p_wilcox), ])),
    sec("KEY GENES", cat(key_genes, "\n")),
    sec("KEY GENES: DESeq2 result (log2 fold change > 0 means higher in DR)",
        print(as.data.frame(res_dr[intersect(key_genes, rownames(res_dr)), c("log2FoldChange", "pvalue", "padj")]))),
    sec("HALLMARK PATHWAYS (gene set enrichment)", print(as.data.frame(gsea)[, c("ID", "NES", "pvalue", "p.adjust")])),
    sec("IMMUNE CELLS: DR vs NORMAL", if (exists("imm_test")) print(imm_test[order(imm_test$p), ]) else cat("Step 11 not run\n")),
    sec("KEY GENE vs IMMUNE CELL SPEARMAN rho", if (exists("cor_mat")) print(round(cor_mat, 2)) else cat("Step 11 not run\n")),
    sec("KEY GENE vs IMMUNE CELL SPEARMAN p-values", if (exists("p_mat")) print(signif(p_mat, 2)) else cat("Step 11 not run\n")),
    sec("TOP CHEMICALS (Comparative Toxicogenomics Database)", if (exists("chem_summary")) print(head(as.data.frame(chem_summary), 15)) else cat("Step 12 not run\n")))
  writeLines(out, file.path(MANIT, "summary_for_interpretation.txt"))
  message("Summary written to: ", file.path(MANIT, "summary_for_interpretation.txt"))
})

message("\nFinished. Open the folder: ", normalizePath(OUT))
print(list.files(OUT))
