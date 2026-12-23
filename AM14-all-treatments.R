
##### MAKE SURE TO READ EVERY LINE OF CODE FOR PLACEHOLDER WORDS AND SYNTAX ERRORS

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

directory <- "C:/Users/WANGI/Desktop/R projects/AM14-all-treatments"

attributes <- read.csv(paste0(directory, "/sample_info_version2.csv"))
attributes <- attributes[-(21:46), ]
readLines("AM14_Adoptive_Transfer_rawCountsWithAnnotations.txt", n = 63)
temp_cts <- read.delim("AM14_Adoptive_Transfer_rawCountsWithAnnotations.txt")
temp_cts <- temp_cts %>%
  filter(!grepl("Ighd\\d", external_gene_name)) %>%
  filter(!grepl("Ighj\\d", external_gene_name)) %>%
  filter(!grepl("Ighv\\d", external_gene_name)) %>%
  filter(!grepl("Igkj\\d", external_gene_name)) %>%
  filter(!grepl("Igkv\\d", external_gene_name)) %>%
  filter(!grepl("Iglj\\d", external_gene_name)) %>%
  filter(!grepl("Iglv\\d", external_gene_name))
# filter(!grepl("7SK", external_gene_name)) %>%
# filter(!grepl("5_8S_rRNA", external_gene_name)) %>%
# filter(!grepl("5S_rRNA", external_gene_name))
temp_cts <- temp_cts[, c(1:4, 12:ncol(temp_cts))]
temp_cts <- temp_cts[!duplicated(temp_cts), ]
temp_cts <- temp_cts[!duplicated(temp_cts$ensembl_gene_id), ]
rownames(temp_cts) <- temp_cts$ensembl_gene_id
rawMatrix <- as.matrix(temp_cts)
# rawMatrix <- as.matrix(read.table("AM14_Adoptive_Transfer_rawCountsWithAnnotations.txt", 
#                         sep = "\t", 
#                         header = TRUE, 
#                         fill = TRUE, 
#                         quote = "", 
#                         comment.char = "", 
#                         stringsAsFactors = FALSE))
gene_names <- rawMatrix[, 2]
rawCountMatrix <- rawMatrix[, (5:24)]
mode(rawCountMatrix) <- "numeric"
storage.mode(rawCountMatrix) <- "integer"
rawCountMatrix[rawCountMatrix < 0] <- 0 
rownames(rawCountMatrix) <- gene_names

treatment <- as.character(attributes$Treatment)
cohort <- as.character(attributes$Cohort)
IVs <- data.frame(row.names = colnames(rawCountMatrix),
                  treatment = treatment,
                  cohort = cohort)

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
#
PL232DGresults <- results(analyzedDataSet, 
                   contrast = c("treatment", "PL23_2DG", "PL23"))
PL232DGresultsFrame <- data.frame(subset(PL232DGresults, !is.na(padj)))
PL232DGresults
write.csv(as.data.frame(PL232DGresults), 
          file = paste0(directory, "/PL232DGresults.csv"))
#
R8482DGresults <- results(analyzedDataSet, 
                          contrast = c("treatment", "R848_2DG", "R848"))
R8482DGresultsFrame <- data.frame(subset(R8482DGresults, !is.na(padj)))
R8482DGresults
write.csv(as.data.frame(R8482DGresults), 
          file = paste0(directory, "/R8482DGresults.csv"))

## log2FoldChange is base 2 logarithm of the ratio of expression levels 
## of treated/control SINCE CONTROL IS THE FIRST TERM IN THE "condition" VECTOR 
## AND IS THEREFORE THE BASELINE REFERENCE

## blue is significant difference in expression, grey is insignificant
plotMA(PL232DGresults, alpha = 0.05, xlim = c(1e+01, 1e+06), ylim = c(-7, 4))
plotMA(R8482DGresults, alpha = 0.05, xlim = c(1e+01, 1e+06), ylim = c(-7, 4))

## histogram of adjusted p-values
hist(PL232DGresults$padj[PL232DGresults$baseMean > 1])
hist(R8482DGresults$padj[R8482DGresults$baseMean > 1])

rlogDataSet <- rlog(analyzedDataSet)
rlogCounts <- assay(rlogDataSet)
rlogCounts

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
EnhancedVolcano(PL232DGresults, 
                lab = rownames(PL232DGresults),
                x = "log2FoldChange", y = "padj",
                pCutoff = 0.05,
                FCcutoff = 1, 
                labSize = 3.0,
                title = "PL23 +2DG vs -2DG dif. ex. genes, p-val < 0.05, FC > 1",
                titleLabSize = 16,
                axisLabSize = 12)
EnhancedVolcano(R8482DGresults, 
                lab = rownames(R8482DGresults),
                x = "log2FoldChange", y = "padj",
                pCutoff = 0.05,
                FCcutoff = 1, 
                labSize = 3.0,
                title = "R848 +2DG vs -2GD dif. ex. genes, p-val < 0.05, FC > 1",
                titleLabSize = 16,
                axisLabSize = 12)

## high log2 fold change means treatment cells upregulate that gene, vv
PL232DGsigGenes <- PL232DGresults[which(PL232DGresults$padj < 0.05), ]
write.csv(as.data.frame(PL232DGsigGenes), 
          file = paste0(directory, "/PL232DGsigGenes.csv"))
head(PL232DGsigGenes[order(PL232DGsigGenes$log2FoldChange), ])
tail(PL232DGsigGenes[order(PL232DGsigGenes$log2FoldChange), ])

R8482DGsigGenes <- R8482DGresults[which(R8482DGresults$padj < 0.005), ]
write.csv(as.data.frame(R8482DGsigGenes), 
          file = paste0(directory, "/R8482DGsigGenes.csv"))
head(R8482DGsigGenes[order(R8482DGsigGenes$log2FoldChange), ])
tail(R8482DGsigGenes[order(R8482DGsigGenes$log2FoldChange), ])

## genes that are downregulated in treatment group:
par(mfrow = c(1, 1))
timd4_plot <- plotCounts(analyzedDataSet, 
           gene = "Timd4",
           intgroup = "treatment",
           returnData = TRUE)
timd4_box_scatter <- ggplot(timd4_plot, aes(x = treatment, 
                        y = count,
                        fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Timd4 (T-cell proliferation, 
       phosphatidylserine receptor for efferocytosis)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
timd4_box_scatter

c1qa_plot <- plotCounts(analyzedDataSet, 
                         gene = "C1qa",
                         intgroup = "treatment",
                         returnData = TRUE)
c1qa_box_scatter <- ggplot(c1qa_plot, aes(x = treatment, 
                                            y = count,
                                            fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "C1qa (initiation of classical complement response,
       promotes efferocytosis)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
c1qa_box_scatter

ccr3_plot <- plotCounts(analyzedDataSet, 
                        gene = "Ccr3",
                        intgroup = "treatment",
                        returnData = TRUE)
ccr3_box_scatter <- ggplot(ccr3_plot, aes(x = treatment, 
                                          y = count,
                                          fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Ccr3 (chemokine receptor, recruits Th2 cells
       during inflammation)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
ccr3_box_scatter

mertk_plot <- plotCounts(analyzedDataSet, 
                        gene = "Mertk",
                        intgroup = "treatment",
                        returnData = TRUE)
mertk_box_scatter <- ggplot(mertk_plot, aes(x = treatment, 
                                          y = count,
                                          fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "MERTK (RTK, promotes efferocytosis,
       immune cell proliferation, B cell activation)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
mertk_box_scatter

cd163_plot <- plotCounts(analyzedDataSet, 
                         gene = "Cd163",
                         intgroup = "treatment",
                         returnData = TRUE)
cd163_box_scatter <- ggplot(cd163_plot, aes(x = treatment, 
                                            y = count,
                                            fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "CD163 (biomarker for lupus glomerulitis)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
cd163_box_scatter

vcam1_plot <- plotCounts(analyzedDataSet, 
                         gene = "Vcam1",
                         intgroup = "treatment",
                         returnData = TRUE)
vcam1_box_scatter <- ggplot(vcam1_plot, aes(x = treatment, 
                                            y = count,
                                            fill = treatment)) +
  geom_signif(comparisons = list(c("PL23", "PL23_2DG"), c("R848", "R848_2DG")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Vcam1 (allows B cell adhesion to APC's,
       enhances BCR signalling)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
vcam1_box_scatter

Pla2g2d_plot <- plotCounts(analyzedDataSet, 
                        gene = "Pla2g2d",
                        intgroup = "treatment",
                        returnData = TRUE)
Pla2g2d_box_scatter <- ggplot(Pla2g2d_plot, aes(x = treatment, 
                                          y = count,
                                          fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Pla2g2d (phospholipase to release arachidonic 
  acid from B cells, promotes inflammation)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
Pla2g2d_box_scatter

Nlrp1b_plot <- plotCounts(analyzedDataSet, 
                           gene = "Nlrp1b",
                           intgroup = "treatment",
                           returnData = TRUE)
Nlrp1b_box_scatter <- ggplot(Nlrp1b_plot, aes(x = treatment, 
                                                y = count,
                                                fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Nlrp1b (promotes inflammasome formation, 
       pyroptosis)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
Nlrp1b_box_scatter

Rab7b_plot <- plotCounts(analyzedDataSet, 
                          gene = "Rab7b",
                          intgroup = "treatment",
                          returnData = TRUE)
Rab7b_box_scatter <- ggplot(Rab7b_plot, aes(x = treatment, 
                                              y = count,
                                              fill = treatment)) +
  geom_signif(comparisons = list(c("PL23", "PL23_2DG"), c("R848", "R848_2DG")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  geom_text(aes(label = cohort), vjust = -0.5) + 
  scale_y_log10() +
  labs(title = "Rab7b (promotes TLR4, TLR9 degradation, 
       vesicle trafficking, exocytosis)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
Rab7b_box_scatter

Il12b_plot <- plotCounts(analyzedDataSet, 
                       gene = "Il12b",
                       intgroup = "treatment",
                       returnData = TRUE)
Il12b_box_scatter <- ggplot(Il12b_plot, aes(x = treatment, 
                                        y = count,
                                        fill = treatment)) +
  geom_signif(comparisons = list(c("PL23", "PL23_2DG"), c("R848", "R848_2DG")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  geom_text(aes(label = cohort), vjust = -0.5) + 
  labs(title = "Il12b (Il-12 activates NK cells and 
  CD8+ T cells, produced by myeloid and B cells)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
Il12b_box_scatter

ptpn22_plot <- plotCounts(analyzedDataSet, 
                         gene = "Ptpn22",
                         intgroup = "treatment",
                         returnData = TRUE)
ptpn22_box_scatter <- ggplot(ptpn22_plot, aes(x = treatment, 
                                            y = count,
                                            fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  geom_signif(comparisons = list(c("PL23", "PL23_2DG"), c("R848", "R848_2DG")),
              map_signif_level = TRUE) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  geom_text(aes(label = cohort), vjust = -0.5) + 
  scale_y_log10() +
  labs(title = "Ptpn22 (T cell receptor signal transduction 
  variation linked to autoimmunity)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
ptpn22_box_scatter

unc93b1_plot <- plotCounts(analyzedDataSet, 
                          gene = "Unc93b1",
                          intgroup = "treatment",
                          returnData = TRUE)
unc93b1_box_scatter <- ggplot(unc93b1_plot, aes(x = treatment, 
                                              y = count,
                                              fill = treatment)) +
  geom_signif(comparisons = list(c("PL23", "PL23_2DG"), c("R848", "R848_2DG")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  geom_text(aes(label = cohort), vjust = -0.5) + 
  scale_y_log10() +
  labs(title = "Unc93b1 (TLR4, TLR7, TLR9 chaperone, 
  allows trafficking of receptor to endosome)",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
unc93b1_box_scatter

lorem_plot <- plotCounts(analyzedDataSet, 
                           gene = "Tnfrsf17",
                           intgroup = "treatment",
                           returnData = TRUE)
lorem_box_scatter <- ggplot(lorem_plot, aes(x = treatment, 
                                                y = count,
                                                fill = treatment)) +
  geom_signif(comparisons = list(c("PL23", "PL23_2DG"), c("R848", "R848_2DG")),
              map_signif_level = TRUE) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  geom_text(aes(label = cohort), vjust = -0.5) + 
  scale_y_log10() +
  labs(title = "BCMA/TNFRSF17",
       x = "Treatment",
       y = "R-log counts") +
  theme(plot.title = element_text(size = 11))
lorem_box_scatter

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
sigGenesNames <- rownames(PL232DGresults)[which(PL232DGresults$padj < 0.01)]
difExGenes <- rlogCounts[sigGenesNames,]
difExGenes <- difExGenes[,  1:10]

pheatmap(difExGenes, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in PL2-3 vs PL2-3 +2DG",
         labels_col = c("PL2-3", "PL2-3", "PL2-3", "PL2-3", "PL2-3", 
                        "PL2-3 +2DG", "PL2-3 +2DG", "PL2-3 +2DG", "PL2-3 +2DG", "PL2-3 +2DG"))

sigGenesNamesR <- rownames(R8482DGresults)[which(R8482DGresults$padj < 0.4)]
difExGenesR <- rlogCounts[sigGenesNamesR,]
difExGenesR <- difExGenesR[,  11:20]

pheatmap(difExGenesR, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in R848 vs R848 +2DG",
         labels_col = c("R848", "R848", "R848", "R848", "R848", 
                        "R848 +2DG", "R848 +2DG", "R848 +2DG", "R848 +2DG", "R848 +2DG"))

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
dotplot(eGO, showCategory = 20, font.size = 6)
plot(barplot(eGO, showCategory = 30))
goplot(eGO)

eGO2 <- pairwise_termsim(eGO)
emapplot(eGO2, showCategory = 25)

## KEGG gene ontology (literally the same thing), needs ENTREZ ID's
sigEntrez <- bitr(sigGenesNames,
                fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Mm.eg.db)
sigEntrezVector <- as.character(sigEntrez$ENTREZID)
kegg <- enrichKEGG(gene = sigEntrezVector,
                   organism = '   LOREM IPSUM    ',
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
highcountsig <- PL23sigGenes[PL23sigGenes$baseMean > 50,]
orderedSigGenes <- highcountsig[order(-highcountsig$stat),]
statList <- orderedSigGenes$stat
statNames <- rownames(orderedSigGenes)
statEntrez <- bitr(statNames,
                  fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = org.Mm.eg.db)
names(statList) <- statEntrez$ENTREZID
statList <- statList[1:2015]
gsea <- gseGO(statList,
              ont = "BP",
              keyType = "ENTREZID",
              OrgDb = "org.Mm.eg.db",
              eps = 1e-300)
head(gsea)
## for the geneSetID parameter, use the GENE ONTOLOGY ID'S returned by gseGO()
gseaplot(gsea, geneSetID = "GO:0007166",
         color.line = "blue", title = "GSEA for cell surface receptor signaling pathway")
gseaplot(gsea, geneSetID = "GO:0002682",
         color.line = "blue", title = "GSEA for regulation of immune system process")
gseaplot(gsea, geneSetID = "GO:0045321",
         color.line = "blue", title = "GSEA for leukocyte activation")
gseaplot(gsea, geneSetID = "GO:0001775",
         color.line = "blue", title = "GSEA for cell activation")
## having a peak (large deviation from enrichment score of 0) at beginning
## means the process encoded by the gene ontology ID is upregulated in the
## treatment group. Peak at end of graph means the process is downregulated