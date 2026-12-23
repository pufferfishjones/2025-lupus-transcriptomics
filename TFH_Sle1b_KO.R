
##### MAKE SURE TO READ EVERY LINE OF CODE FOR PLACEHOLDER WORDS AND SYNTAX ERRORS

library(readxl)
library(DESeq2)
library(gplots)
library(ggplot2)
library(ggsignif)
library(RColorBrewer)
library(genefilter)
library(pheatmap)
library(PoiClaClu)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(dplyr)
library(clusterProfiler)
library(enrichplot)
library(EnhancedVolcano)
library(ggnewscale)
library(DOSE)
library(topGO)
library(ggarchery)
library(pathview)
library(ReactomePA)
library(stats)
library(biomaRt)

directory <- "C:/Users/WANGI/OneDrive - UT Health San Antonio/Desktop/R projects/TFH_Sle1b_KO"

attributes <- read.csv(paste0(directory, "/Gls1_KO_TFH_Sle1b_and_B6_sampleAttributesWithFiles.csv"))
# attributes <- attributes[(8:15), ]
temp_cts <- as.data.frame(read_excel("Gls1_KO_TFH_Sle1b_and_B6_rawCountsWithAnnotations.xlsx"))
temp_cts <- temp_cts %>%
  filter(!grepl("Ighd\\d", external_gene_name)) %>%
  filter(!grepl("Ighj\\d", external_gene_name)) %>%
  filter(!grepl("Ighv\\d", external_gene_name)) %>%
  filter(!grepl("Igkj\\d", external_gene_name)) %>%
  filter(!grepl("Igkv\\d", external_gene_name)) %>%
  filter(!grepl("Iglj\\d", external_gene_name)) %>%
  filter(!grepl("Iglv\\d", external_gene_name)) %>% 
  filter(!grepl("Trav\\d", external_gene_name)) %>%
  filter(!grepl("Traj\\d", external_gene_name)) %>% 
  filter(!grepl("Gm\\d", external_gene_name)) %>% 
  filter(!grepl("\\dRik", external_gene_name)) %>% 
  filter(!grepl("Gls", external_gene_name))
temp_cts <- temp_cts[!duplicated(temp_cts), ]
temp_cts <- temp_cts[!duplicated(temp_cts$ensembl_gene_id), ]
rownames(temp_cts) <- temp_cts$ensembl_gene_id
rawMatrix <- as.matrix(temp_cts)
gene_names <- rawMatrix[, 2]
rawCountMatrix <- rawMatrix[, -(1:4)]
mode(rawCountMatrix) <- "numeric"
storage.mode(rawCountMatrix) <- "integer"
# rawCountMatrix <- matrix(as.numeric(rawCountMatrix), nrow = nrow(rawCountMatrix))
# rawCountMatrix <- pmax(rawCountMatrix, 0) 
rownames(rawCountMatrix) <- gene_names
# rawCountMatrix <- rawCountMatrix[, -(1:7)]

animal <- as.character(attributes$Sample.Name)
colnames(rawCountMatrix) <- animal
sle <- c("B6", "B6", "B6", "B6", "B6", "B6", "B6", "Sle1b", "Sle1b", "Sle1b", "Sle1b", "Sle1b", "Sle1b", "Sle1b", "Sle1b")
genotype <- c("WT", "WT", "WT", "WT", "Gls1_KO", "Gls1_KO", "Gls1_KO", 
              "WT", "WT", "WT", "WT", "Gls1_KO", "Gls1_KO", "Gls1_KO", "Gls1_KO")
IVs <- data.frame(row.names = colnames(rawCountMatrix),
                  sle = sle, 
                  genotype = genotype)

## use DESeqDataSetFromHTSeqCount for HTSeq inputs
dataSet <- DESeqDataSetFromMatrix(countData = rawCountMatrix,
                                  design = ~ sle + genotype,
                                  colData = IVs)
many <- rowSums(counts(dataSet) >= 10) >= 5
dataSet <- dataSet[many,]
head(dataSet)

pois <- PoissonDistance(t(counts(dataSet)))
poisMatrix <- as.matrix(pois$dd)
rownames(poisMatrix) <- dataSet$condition
colnames(poisMatrix) <- NULL

pinkPalette = colorRampPalette(rev(brewer.pal(9, "RdPu")))(255)
pheatmap(poisMatrix,
         clustering_distance_rows = pois$dd,
         clustering_distance_cols = pois$dd,
         col = pinkPalette)

colData(dataSet)$group <- factor(paste0(colData(dataSet)$sle, "_", colData(dataSet)$genotype))
design(dataSet) <- ~ group
analyzedDataSet <- DESeq(dataSet)

resultsNames(analyzedDataSet)
results <- results(analyzedDataSet, 
                   contrast = c("group", "Sle1b_Gls1_KO", "Sle1b_WT"))
results
resultsTable <- data.frame(subset(results, !is.na(padj)))
head(resultsTable)
write.csv(as.data.frame(results), 
          file = paste0(directory, "/Sle1b-results.csv"))

resultsB6 <- results(analyzedDataSet, 
                     contrast = c("group", "B6_Gls1_KO", "B6_WT"))
resultsB6
resultsTableB6 <- data.frame(subset(resultsB6, !is.na(padj)))
head(resultsTableB6)
write.csv(as.data.frame(resultsB6), 
          file = paste0(directory, "/B6-results.csv"))

## log2FoldChange is base 2 logarithm of the ratio of expression levels 
## of treated/control SINCE CONTROL IS THE FIRST TERM IN THE "condition" VECTOR 
## AND IS THEREFORE THE BASELINE REFERENCE

## blue is significant difference in expression, grey is insignificant
plotMA(results, alpha = 0.05, xlim = c(1e+01, 1e+06), ylim = c(-4, 4))
plotMA(resultsB6, alpha = 0.05, xlim = c(1e+01, 1e+06), ylim = c(-4, 4))

## histogram of adjusted p-values
hist(results$padj[results$baseMean > 1])
hist(resultsB6$padj[resultsB6$baseMean > 1])

rlogDataSet <- rlog(analyzedDataSet)
rlogCounts <- assay(rlogDataSet)

## scatterplot of sample 2 vs sample 1 before and after rlog transformation
## not really a comparison of results, rather just shows how rlog accounts 
## for low expression levels by minimizing noise
par(mfrow = c(1, 2))
plot(log2(1+counts(analyzedDataSet, normalized = TRUE)[, 1:2]), 
     col = "#00000010", 
     pch = 20, cex = 0.3)
plot(assay(rlogDataSet)[, 1:2], 
     col = "#00000010", 
     pch = 20, cex = 0.3)

## PCA plots show how much a variable contributes to variation
## in gene expression results. PC1, here explains that 83% of
## variation can be attributed to the treatment group that the
## samples came from (treatment vs control)
## ***Note that the variable PC2 is measuring is unknown. It 
## might be age, sex, race or something else. We don't know.
## PC2 is always perpendicular/orthogonal to PC1, even if you
## don't know what it's measuring
pcaData <- plotPCA(rlogDataSet, 
                   intgroup = c("genotype", "sle"),
                   returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
# need to use both shape and color, need ggplot2 since regular plotPCA() sucks
ggplot(pcaData, aes(x = PC1, y = PC2, color = genotype, shape = sle)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_minimal()

## DO NOT USE TRANSFORMED DATA FOR ENHANCED VOLCANO
notGls <- results[rownames(results) != "Gls", ]
notGlsB6 <- resultsB6[rownames(resultsB6) != "Gls", ]
EnhancedVolcano(notGls, 
                lab = rownames(notGls),
                x = "log2FoldChange", y = "padj",
                pCutoff = 0.05,
                FCcutoff = 1, 
                xlim = c(-5, 5),
                ylim = c(0, 15),
                labSize = 3.0,
                title = "Sle1b Gls1 KO vs WT dif. ex. genes",
                subtitle = "p-val < 0.05, FC > 1, excluding Gls",
                titleLabSize = 16,
                subtitleLabSize = 13,
                axisLabSize = 12)
EnhancedVolcano(notGlsB6, 
                lab = rownames(notGlsB6),
                x = "log2FoldChange", y = "padj",
                pCutoff = 0.05,
                FCcutoff = 1, 
                xlim = c(-5, 7),
                ylim = c(0, 20),
                labSize = 3.0,
                title = "B6 Gls1 KO vs WT dif. ex. genes, p-val < 0.05, FC > 1",
                subtitle = "p-val < 0.05, FC > 1, excluding Gls",
                titleLabSize = 16,
                subtitleLabSize = 13,
                axisLabSize = 12)

## high log2 fold change means treatment cells upregulate that gene, vv
sigGenes <- notGls[which(notGls$padj < 0.05), ]
write.csv(as.data.frame(sigGenes), 
          file = paste0(directory, "/Sle_sigGenes.csv"))
head(sigGenes[order(sigGenes$log2FoldChange), ])
tail(sigGenes[order(sigGenes$log2FoldChange), ])

sigGenesB6 <- notGlsB6[which(notGlsB6$padj < 0.05), ]
write.csv(as.data.frame(sigGenesB6), 
          file = paste0(directory, "/B6_sigGenes.csv"))
head(sigGenesB6[order(sigGenesB6$log2FoldChange), ])
tail(sigGenesB6[order(sigGenesB6$log2FoldChange), ])

## genes that are downregulated in treatment group:
par(mfrow = c(1, 1))
ager_plot <- plotCounts(analyzedDataSet, 
                         gene = "Ager",
                         intgroup = "group",
                         returnData = TRUE)
ager_box_scatter <- ggplot(ager_plot, aes(x = group, 
                                            y = count,
                                            fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "AGER (immunoglobulin receptor, 
       pro-inflammatory and binds to nuclear proteins
       after apoptosis, promotes cytokine release,
       expressed following TCR activation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
ager_box_scatter

h2q3_plot <- plotCounts(analyzedDataSet, 
                        gene = "H2-Q3",
                        intgroup = "group",
                        returnData = TRUE)
h2q3_box_scatter <- ggplot(h2q3_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "H2-Q3 (MHC I mouse equivalent, 
       enables antigen presentation in T cells)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
h2q3_box_scatter

##### F2RL1 also dif ex in B6, not relevant !!!

il18_plot <- plotCounts(analyzedDataSet, 
                        gene = "Il18",
                        intgroup = "group",
                        returnData = TRUE)
il18_box_scatter <- ggplot(il18_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "IL-18 (pro-inflammatory cytokine,
  induces IFN gamma production in Th1 cells)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
il18_box_scatter

klrk1_plot <- plotCounts(analyzedDataSet, 
                        gene = "Klrk1",
                        intgroup = "group",
                        returnData = TRUE)
klrk1_box_scatter <- ggplot(klrk1_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "KLRK1 (CD8+ T cell costimulation receptor,
  killer T cell activation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
klrk1_box_scatter

lorem_plot <- plotCounts(analyzedDataSet, 
                         gene = "Maf",
                         intgroup = "group",
                         returnData = TRUE)
lorem_box_scatter <- ggplot(lorem_plot, aes(x = group, 
                                            y = count,
                                            fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "c-Maf (transcription factor regulating cytokine
       producing in Tfh cells, initiates and maintains
       Tfh differentiation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
lorem_box_scatter

icos_plot <- plotCounts(analyzedDataSet, 
                        gene = "Icos",
                        intgroup = "group",
                        returnData = TRUE)
icos_box_scatter <- ggplot(icos_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "ICOS (costimulatory receptor
  for TFH cell polarization and activation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
icos_box_scatter

il21_plot <- plotCounts(analyzedDataSet, 
                        gene = "Il21",
                        intgroup = "group",
                        returnData = TRUE)
il21_box_scatter <- ggplot(il21_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "IL-21 (crucial cytokine for
  germinal center formation and Tfh differentiation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
il21_box_scatter

gp96_plot <- plotCounts(analyzedDataSet, 
                        gene = "Hsp90b1",
                        intgroup = "group",
                        returnData = TRUE)
gp96_box_scatter <- ggplot(gp96_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "gp96/HSP90B1 (master chaperone
  for TLR trafficking out of the ER)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
gp96_box_scatter

unc93b1_plot <- plotCounts(analyzedDataSet, 
                        gene = "Unc93b1",
                        intgroup = "group",
                        returnData = TRUE)
unc93b1_box_scatter <- ggplot(unc93b1_plot, aes(x = group, 
                                          y = count,
                                          fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Unc93b1 (TLR 4/7/9 chaperone
  for TLR trafficking out of the ER)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
unc93b1_box_scatter

Tnip1_plot <- plotCounts(analyzedDataSet, 
                           gene = "Tnip1",
                           intgroup = "group",
                           returnData = TRUE)
Tnip1_box_scatter <- ggplot(Tnip1_plot, aes(x = group, 
                                                y = count,
                                                fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "TNIP1 (anti inflammatory inhibition
  of NF-κB activation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
Tnip1_box_scatter

Bcl6_plot <- plotCounts(analyzedDataSet, 
                         gene = "Bcl6",
                         intgroup = "group",
                         returnData = TRUE)
Bcl6_box_scatter <- ggplot(Bcl6_plot, aes(x = group, 
                                            y = count,
                                            fill = group)) +
  geom_signif(comparisons = list(c("B6_WT", "B6_Gls1_KO"), c("Sle1b_WT", "Sle1b_Gls1_KO")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Bcl6 (crucial transcription factor
  for Tfh differentiation and GC formation)",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
Bcl6_box_scatter

## use ggsave(filename = "something.png") to save the current displayed
## plot as a png with same dimensions as window in the project directory

## heatmap of rlog transformed data using euclidean distance
## dist() assumes euclidean distance
euclidDist <- dist(t(rlogCounts))
euclidDistMatrix <- as.matrix(euclidDist)
rownames(euclidDistMatrix) <- condition
colnames(euclidDistMatrix) <- NULL

pheatmap(euclidDistMatrix,
         clustering_distance_rows = euclidDist,
         clustering_distance_cols = euclidDist,
         col = pinkPalette)
## notice how rlog transformation does not affect clustering

## heatmap based on gene expression counts of top 20 genes
## not based on log2 fold change okay
## not very useful??
top20count <- order(rowMeans(counts(analyzedDataSet, normalized = TRUE)),
                    decreasing = TRUE)[1:20]
samplesConditions <- as.data.frame(colData(analyzedDataSet)[, "condition"])
rownames(samplesConditions) <- colnames(rlogCounts)

pheatmap(rlogCounts[top20count,],
         cluster_rows = FALSE,
         show_rownames = FALSE,
         cluster_cols = FALSE,
         annotation = samplesConditions)

## heatmap based on differentially expressed genes (p adj < 10e-50)
## only shows WHICH genes are different, but is not ordered by their difference
sigGenesNames <- rownames(results)[which(results$padj < 0.01)]
difExGenes <- rlogCounts[sigGenesNames,]
difExGenes <- difExGenes[,  8:15]

pheatmap(difExGenes, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in Sle1b WT vs Sle1b Gls1 KO",
         labels_col = c("WT", "WT", "WT", "WT", "Gls1 KO", "Gls1 KO", "Gls1 KO", "Gls1 KO"))

sigGenesNamesB6 <- rownames(resultsB6)[which(resultsB6$padj < 0.01)]
difExGenesB6 <- rlogCounts[sigGenesNamesB6,]
difExGenesB6 <- difExGenesB6[,  1:7]

pheatmap(difExGenesB6, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in B6 WT vs B6 Gls1 KO",
         labels_col = c("WT", "WT", "WT", "WT", "Gls1 KO", "Gls1 KO", "Gls1 KO"))

## gene ontology from cluster profiler package, needs ENSEMBL ID's
ensembl <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl")
sig_ensembl_ids <- getBM(attributes = c("mgi_symbol", "ensembl_gene_id"),
                         filters = "mgi_symbol",
                         values = sigGenesNames,
                         mart = ensembl)
sig_ensembl_ids <- as.character(sig_ensembl_ids$ensembl_gene_id)
eGO <- enrichGO(gene = sig_ensembl_ids,
                universe = as.character(rawMatrix[, "ensembl_gene_id"]),
                keyType = "ENSEMBL",
                OrgDb = org.Mm.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05,
                readable = TRUE)
eGODataFrame <- data.frame(eGO)
head(eGODataFrame)
write.csv(eGODataFrame, "Sle_gene_ontology_results.csv")

sig_ensembl_ids_B6 <- getBM(attributes = c("mgi_symbol", "ensembl_gene_id"),
                         filters = "mgi_symbol",
                         values = sigGenesNamesB6,
                         mart = ensembl)
sig_ensembl_ids_B6 <- as.character(sig_ensembl_ids_B6$ensembl_gene_id)
eGOB6 <- enrichGO(gene = sig_ensembl_ids_B6,
                universe = as.character(rawMatrix[, "ensembl_gene_id"]),
                keyType = "ENSEMBL",
                OrgDb = org.Mm.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05,
                readable = TRUE)
eGODataFrameB6 <- data.frame(eGOB6)
head(eGODataFrameB6)
write.csv(eGODataFrameB6, "B6_gene_ontology_results.csv")

## gene ontology dot plots, bar plots, and web plots
dotplot(eGO, showCategory = 20) +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 14))
plot(barplot(eGO, showCategory = 20)) +
       theme(axis.text.y = element_text(size = 10),
             axis.text.x = element_text(size = 14))
# goplot(eGO, showCategory = 20, color = "padj")

eGO2 <- pairwise_termsim(eGO)
emapplot(eGO2, showCategory = 25)

foldChangeVector <- sigGenes$log2FoldChange
sigNameVector <- rownames(sigGenes)
names(foldChangeVector) <- sigNameVector
cnetplot(eGO, foldChange = foldChangeVector, layout = "kk", node_label = "all", circular = TRUE)

dotplot(eGOB6, showCategory = 20) +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 14))

foldChangeVectorB6 <- sigGenesB6$log2FoldChange
sigNameVectorB6 <- rownames(sigGenesB6)
names(foldChangeVectorB6) <- sigNameVectorB6
cnetplot(eGOB6, foldChange = foldChangeVectorB6, layout = "kk", node_label = "all", circular = TRUE)

## KEGG gene ontology (literally the same thing), needs ENTREZ ID's
sigEntrez <- bitr(sigGenesNames,
                  fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = org.Mm.eg.db)
sigEntrezVector <- as.character(sigEntrez$ENTREZID)
kegg <- enrichKEGG(gene = sigEntrezVector,
                   organism = 'mmu',
                   pvalueCutoff = 0.05)
head(kegg)

sigL2FC <- sigGenes$log2FoldChange
names(sigL2FC) <- sigEntrezVector

## pathway diagram png for    LOREM IPSUM     signalling pathway
LOREM_IPSUM <- pathview(gene.data = sigL2FC,
                        pathway.id = "    LOREM IPSUM    ",
                        species = "    LOREM IPSUM    ",
                        limit = list(gene = 3, cpd = 1))

## GSEA gene set enrichment analysis
highcountsig <- sigGenes[sigGenes$baseMean > 50,]
orderedSigGenes <- highcountsig[order(-highcountsig$stat),]
statList <- orderedSigGenes$stat
statNames <- rownames(orderedSigGenes)
statEntrez <- bitr(statNames,
                   fromType = "SYMBOL",
                   toType = "ENTREZID",
                   OrgDb = org.Mm.eg.db)
names(statList) <- statEntrez$ENTREZID
temp <- as.matrix(statList)
statList <- statList[1:414]
gsea <- gseGO(statList,
              ont = "BP",
              keyType = "ENTREZID",
              OrgDb = "org.Mm.eg.db",
              eps = 1e-300)
head(gsea)

## it's all "response to stimulus"

## for the geneSetID parameter, use the GENE ONTOLOGY ID'S returned by gseGO()
gseaplot(gsea, geneSetID = "GO:0007166",
         color.line = "blue", title = "GSEA for cell surface receptor signaling pathway")
## having a peak (large deviation from enrichment score of 0) at beginning
## means the process encoded by the gene ontology ID is upregulated in the
## treatment group. Peak at end of graph means the process is downregulated