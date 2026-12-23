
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

directory <- "C:/Users/WANGI/OneDrive - UT Health San Antonio/Desktop/R projects/AM14-MRL-LPR"

attributes <- read.csv(paste0(directory, "/sample_info_version2.csv"))
temp_cts <- read.delim("AM14_MRLlpr_rawCountsWithAnnotations.txt")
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
  filter(!grepl("\\dRik", external_gene_name))
temp_cts <- temp_cts[!duplicated(temp_cts), ]
temp_cts <- temp_cts[!duplicated(temp_cts$ensembl_gene_id), ]
rownames(temp_cts) <- temp_cts$ensembl_gene_id
rawMatrix <- as.matrix(temp_cts)
gene_names <- rawMatrix[, 2]
rawCountMatrix <- rawMatrix[, -(1:11)]
mode(rawCountMatrix) <- "numeric"
storage.mode(rawCountMatrix) <- "integer"
# rawCountMatrix <- matrix(as.numeric(rawCountMatrix), nrow = nrow(rawCountMatrix))
# rawCountMatrix <- pmax(rawCountMatrix, 0) 
rownames(rawCountMatrix) <- gene_names
# rawCountMatrix <- rawCountMatrix[, -(1:7)]

cohort <- as.character(attributes$Cohort)[-c(1:29)]
treatment <- as.character(attributes$Treatment)[-c(1:29)]
IVs <- data.frame(row.names = colnames(rawCountMatrix),
                  cohort = cohort, 
                  treatment = treatment)

## use DESeqDataSetFromHTSeqCount for HTSeq inputs
dataSet <- DESeqDataSetFromMatrix(countData = rawCountMatrix,
                                  design = ~ cohort + treatment,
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

analyzedDataSet <- DESeq(dataSet)

resultsNames(analyzedDataSet)
results <- results(analyzedDataSet, 
                   contrast = c("treatment", "2DG", "Control"))
results
resultsTable <- data.frame(subset(results, !is.na(padj)))
head(resultsTable)
write.csv(as.data.frame(results), 
          file = paste0(directory, "/results.csv"))

## log2FoldChange is base 2 logarithm of the ratio of expression levels 
## of treated/control SINCE CONTROL IS THE FIRST TERM IN THE "condition" VECTOR 
## AND IS THEREFORE THE BASELINE REFERENCE

## blue is significant difference in expression, grey is insignificant
plotMA(results, alpha = 0.05, xlim = c(1e+01, 1e+06), ylim = c(-4, 4))

## histogram of adjusted p-values
hist(results$padj[results$baseMean > 1])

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
                   intgroup = c("treatment", "cohort"),
                   returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
# need to use both shape and color, need ggplot2 since regular plotPCA() sucks
ggplot(pcaData, aes(x = PC1, y = PC2, color = treatment, shape = cohort)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_minimal()

## DO NOT USE TRANSFORMED DATA FOR ENHANCED VOLCANO
EnhancedVolcano(results, 
                lab = rownames(results),
                x = "log2FoldChange", y = "padj",
                pCutoff = 0.05,
                FCcutoff = 1, 
                xlim = c(-5, 5),
                ylim = c(0, 15),
                labSize = 3.0,
                title = "AM14 MRL/lpr +/-2DG  dif. ex. genes",
                subtitle = "p-val < 0.05, FC > 1",
                titleLabSize = 16,
                subtitleLabSize = 13,
                axisLabSize = 12)

## high log2 fold change means treatment cells upregulate that gene, vv
sigGenes <- results[which(results$padj < 0.05), ]
write.csv(as.data.frame(sigGenes), 
          file = paste0(directory, "/sigGenes.csv"))
head(sigGenes[order(sigGenes$log2FoldChange), ])
tail(sigGenes[order(sigGenes$log2FoldChange), ])

## genes that are downregulated in treatment group:
par(mfrow = c(1, 1))
lorem_plot <- plotCounts(analyzedDataSet, 
                         gene = "Tnfrsf17",
                         intgroup = "treatment",
                         returnData = TRUE)
lorem_box_scatter <- ggplot(lorem_plot, aes(x = treatment, 
                                            y = count,
                                            fill = treatment)) +
  geom_signif(comparisons = list(c("Control", "2DG")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "TNFRSF17",
       x = "Group",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
lorem_box_scatter

gp96_plot <- plotCounts(analyzedDataSet, 
                        gene = "Hsp90b1",
                        intgroup = "treatment",
                        returnData = TRUE)
gp96_box_scatter <- ggplot(gp96_plot, aes(x = treatment, 
                                          y = count,
                                          fill = treatment)) +
  geom_signif(comparisons = list(c("Control", "2DG")),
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
                           intgroup = "treatment",
                           returnData = TRUE)
unc93b1_box_scatter <- ggplot(unc93b1_plot, aes(x = treatment, 
                                                y = count,
                                                fill = treatment)) +
  geom_signif(comparisons = list(c("Control", "2DG")),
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
sigGenesNames <- rownames(results)[which(results$padj < 0.05)]
difExGenes <- rlogCounts[sigGenesNames,]

pheatmap(difExGenes, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in MRL/lpr WT vs MRL/lpr +2DG",
         labels_col = c("Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl",
                        "2DG", "2DG", "2DG", "2DG", "2DG", "2DG", "2DG", "2DG", "2DG"))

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
write.csv(eGODataFrame, "gene_ontology_results.csv")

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