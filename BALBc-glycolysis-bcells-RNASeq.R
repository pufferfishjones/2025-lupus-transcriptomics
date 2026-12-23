
##### MAKE SURE TO READ EVERY LINE OF CODE FOR PLACEHOLDER WORDS AND SYNTAX ERRORS

library(DESeq2)
library(gplots)
library(ggplot2)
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

directory <- "C:/Users/izzyw/OneDrive/Desktop/RProjects/BALBc-glycolysis-bcells-RNASeq"

attributes<- read.csv(paste0(directory, "/BALBc_R848_2DG_sampleAttributesWithFiles.csv"))
rawMatrix <- as.matrix(read.table("BALBc_R848_2DG_rawCounts.txt", header = TRUE))
rawCountMatrix <- rawMatrix[, -1]
mode(rawCountMatrix) <- "numeric"
storage.mode(rawCountMatrix) <- "integer"
rawCountMatrix[rawCountMatrix < 0] <- 0 

thisEnsembl <- as.character(rawMatrix[, "Symbol"])
ensembl <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl")
# geneNames <- getBM(attributes = c("ensembl_gene_id", "mgi_symbol"),
#                    filters = "ensembl_gene_id",
#                    values = thisEnsembl,
#                    mart = ensembl)
# missingEnsembl <- setdiff(thisEnsembl, geneNames$ensembl_gene_id)
# missingEnsembl
rownames(rawCountMatrix) <- thisEnsembl

treatment <- as.character(attributes$Treatment)
animal <- as.character(attributes$Animal)
IVs <- data.frame(row.names = colnames(rawCountMatrix),
                  treatment = treatment,
                  animal = animal)

## use DESeqDataSetFromHTSeqCount for HTSeq inputs
dataSet <- DESeqDataSetFromMatrix(countData = rawCountMatrix,
                                  design = ~ treatment,
                                  colData = IVs)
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
results <- results(analyzedDataSet)
results
write.csv(as.data.frame(results), 
          file = paste0(directory, "/results_R848_2DG.csv"))
resultsR848 <- results(analyzedDataSet, 
                       contrast = c("treatment", "R848", "control"))
write.csv(as.data.frame(results), 
          file = paste0(directory, "/results_R848.csv"))

## log2FoldChange is base 2 logarithm of the ratio of expression levels 
## of treated/control SINCE CONTROL IS THE FIRST TERM IN THE "condition" VECTOR 
## AND IS THEREFORE THE BASELINE REFERENCE

## blue is significant difference in expression, grey is insignificant
par(mfrow = c(1, 1))
plotMA(results, alpha = 0.0001, xlim = c(1e+01, 1e+06), ylim = c(-12, 12))

## histogram of adjusted p-values
hist(results$padj[results$baseMean > 1])

rlogDataSet <- rlog(analyzedDataSet)
rlogCounts <- assay(rlogDataSet)
rlogCounts

## scatterplot of sample 2 vs sample 1 before and after rlog transformation
## not really a comparison of results, rather just shows how rlog accounts 
## for low expression levels by minimizing noise
par(mfrow = c(1, 2))       # this divides plotting window into 1 row, 2 cols btw
                           # do par(mfrow = c(1, 1)) to revert to original size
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
                   intgroup = c("treatment", "animal"),
                   returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
# need to use both shape and color, need ggplot2 since regular plotPCA() sucks
ggplot(pcaData, aes(x = PC1, y = PC2, color = treatment, shape = animal)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_minimal()

## high log2 fold change means treatment cells upregulate that gene, vv
sigGenes <- results[which(results$padj < 0.005), ]
write.csv(as.data.frame(sigGenes), 
          file = paste0(directory, "/sigGenes.csv"))
sigEnsembl <- as.character(rownames(sigGenes))
geneNames <- getBM(attributes = c("ensembl_gene_id", "mgi_symbol"),
                   filters = "ensembl_gene_id",
                   values = sigEnsembl,
                   mart = ensembl)
geneNames <- geneNames[!duplicated(geneNames$ensembl_gene_id), ]
symbol_lookup <- setNames(geneNames$mgi_symbol, geneNames$ensembl_gene_id)
new_rownames <- ifelse(
  !is.na(symbol_lookup[sigEnsembl]) & symbol_lookup[sigEnsembl] != "",
  symbol_lookup[sigEnsembl],
  sigEnsembl
)
rownames(sigGenes) <- new_rownames
head(sigGenes[order(sigGenes$log2FoldChange), ])
tail(sigGenes[order(sigGenes$log2FoldChange), ])

## DO NOT USE TRANSFORMED DATA FOR ENHANCED VOLCANO
EnhancedVolcano(sigGenes, 
                lab = rownames(sigGenes),
                x = "log2FoldChange", y = "padj",
                pCutoff = 10e-5,
                FCcutoff = 2, 
                labSize = 3.0,
                title = "Differentially expressed genes in B cells of BALBc mice 
                treated with R848+2DG vs control",
                titleLabSize = 16,
                axisLabSize = 12)
# EnhancedVolcano(sigGenes, 
#                 lab = rownames(sigGenes),
#                 x = "log2FoldChange", y = "padj",
#                 pCutoff = 10e-5,
#                 FCcutoff = 2, 
#                 labSize = 3.0,
#                 title = "Differentially expressed genes in B cells of BALBc mice 
#                 treated with R848 vs control",
#                 titleLabSize = 16,
#                 axisLabSize = 12)

## genes that are downregulated in treatment group:
par(mfrow = c(1, 1))
fosb_plot <- plotCounts(analyzedDataSet, 
           gene = "ENSMUSG00000003545",
           intgroup = "treatment",
           returnData = TRUE)

fosb_box_scatter <- ggplot(fosb_plot, aes(x = treatment, 
                        y = count,
                        fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "FosB counts")
fosb_box_scatter 

hspa1a_plot <- plotCounts(analyzedDataSet, 
                        gene = "ENSMUSG00000091971",
                        intgroup = "treatment",
                        returnData = TRUE)

hspa1a_box_scatter <- ggplot(hspa1a_plot, aes(x = treatment, 
                                          y = count,
                                          fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Hspa1a counts")
hspa1a_box_scatter

hspa1b_plot <- plotCounts(analyzedDataSet, 
                          gene = "ENSMUSG00000090877",
                          intgroup = "treatment",
                          returnData = TRUE)

hspa1b_box_scatter <- ggplot(hspa1b_plot, aes(x = treatment, 
                                              y = count,
                                              fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Hspa1b counts")
hspa1b_box_scatter

Gm43058_plot <- plotCounts(analyzedDataSet, 
                          gene = "ENSMUSG00000091971",
                          intgroup = "treatment",
                          returnData = TRUE)

Gm43058_box_scatter <- ggplot(Gm43058_plot, aes(x = treatment, 
                                              y = count,
                                              fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Gm43058 counts")
Gm43058_box_scatter

Cd207_plot <- plotCounts(analyzedDataSet, 
                           gene = "ENSMUSG00000034783",
                           intgroup = "treatment",
                           returnData = TRUE)

Cd207_box_scatter <- ggplot(Cd207_plot, aes(x = treatment, 
                                                y = count,
                                                fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Cd207 counts")
Cd207_box_scatter

# upregulated genes
cyp1a1_plot <- plotCounts(analyzedDataSet, 
                           gene = "ENSMUSG00000032315",
                           intgroup = "treatment",
                           returnData = TRUE)

cyp1a1_box_scatter <- ggplot(cyp1a1_plot, aes(x = treatment, 
                                                y = count,
                                                fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Cyp1a1 counts")
cyp1a1_box_scatter

Il6_plot <- plotCounts(analyzedDataSet, 
                         gene = "ENSMUSG00000025746",
                         intgroup = "treatment",
                         returnData = TRUE)

Il6_box_scatter <- ggplot(Il6_plot, aes(x = treatment, 
                                            y = count,
                                            fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Il-6 counts")
Il6_box_scatter

Cldn2_plot <- plotCounts(analyzedDataSet, 
                       gene = "ENSMUSG00000047230",
                       intgroup = "treatment",
                       returnData = TRUE)

Cldn2_box_scatter <- ggplot(Cldn2_plot, aes(x = treatment, 
                                        y = count,
                                        fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Cldn2 counts")
Cldn2_box_scatter

Cdh16_plot <- plotCounts(analyzedDataSet, 
                       gene = "ENSMUSG00000031881",
                       intgroup = "treatment",
                       returnData = TRUE)

Cdh16_box_scatter <- ggplot(Cdh16_plot, aes(x = treatment, 
                                        y = count,
                                        fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "Cdh16 counts")
Cdh16_box_scatter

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
samplesConditions <- as.data.frame(colData(analyzedDataSet)[, "treatment"])
rownames(samplesConditions) <- colnames(rlogCounts)

pheatmap(rlogCounts[top20count,],
         cluster_rows = FALSE,
         show_rownames = FALSE,
         cluster_cols = FALSE,
         annotation = samplesConditions)

## heatmap based on differentially expressed genes (p adj < 10e-50)
## only shows WHICH genes are different, but is not ordered by their difference
rlogEnsembl <- as.character(rownames(rlogCounts))
rlogNames <- getBM(attributes = c("ensembl_gene_id", "mgi_symbol"),
                   filters = "ensembl_gene_id",
                   values = rlogEnsembl,
                   mart = ensembl)
rlogNames <- rlogNames[!duplicated(rlogNames$ensembl_gene_id), ]
symbol_lookup <- setNames(rlogNames$mgi_symbol, rlogNames$ensembl_gene_id)
new_rownames <- ifelse(
  !is.na(symbol_lookup[rlogEnsembl]) & symbol_lookup[rlogEnsembl] != "",
  symbol_lookup[rlogEnsembl],
  rlogEnsembl
)
rownames(rlogCounts) <- new_rownames
sigGenesNames <- rownames(sigGenes)[which(sigGenes$padj < 10e-70)]
sigGenesNames
difExGenes <- rlogCounts[sigGenesNames,]

pheatmap(difExGenes, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in control vs R848+2DG")

## gene ontology from cluster profiler package, needs ENSEMBL ID's
eGO <- enrichGO(gene = sigEnsembl,
                universe = as.character(rownames(rawCountMatrix)),
                keyType = "ENSEMBL",
                OrgDb = org.Mm.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05,
                readable = TRUE)
eGODataFrame <- data.frame(eGO)
head(eGODataFrame)
write.csv(eGODataFrame, "gene_ontology_results.csv")

## KEGG gene ontology (literally the same thing), needs ENTREZ ID's
sigEntrez <- bitr(sigEnsembl,
                fromType = "ENSEMBL",
                toType = "ENTREZID",
                OrgDb = org.Mm.eg.db)
sigEntrezVector <- as.character(sigEntrez$ENTREZID)
kegg <- enrichKEGG(gene = sigEntrezVector,
                   organism = 'mmu',
                   pvalueCutoff = 0.05)
head(kegg)

sigL2FC <- sigGenes$log2FoldChange
names(sigL2FC) <- sigEntrezVector

## pathway diagram png for epstein barr virus infection signalling pathway
mmu05169 <- pathview(gene.data = sigL2FC,
                     pathway.id = "mmu05169",
                     species = "mmu",
                     limit = list(gene = 3, cpd = 1))

# literally just cell cycle
mmu04110 <- pathview(gene.data = sigL2FC,
                     pathway.id = "mmu04110",
                     species = "mmu",
                     limit = list(gene = 3, cpd = 1))

# Human T-cell leukemia virus 1 infection
mmu05166 <- pathview(gene.data = sigL2FC,
                     pathway.id = "mmu05166",
                     species = "mmu",
                     limit = list(gene = 3, cpd = 1))

# cellular senescence
mmu04218 <- pathview(gene.data = sigL2FC,
                     pathway.id = "mmu04218",
                     species = "mmu",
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
statList <- statList[-(4527:4712)]
gsea <- gseGO(statList,
              ont = "BP",
              keyType = "ENTREZID",
              OrgDb = "org.Mm.eg.db",
              eps = 1e-300)
head(gsea)
## for the geneSetID parameter, use the GENE ONTOLOGY ID'S returned by gseGO()
# mitotic cell cycle processes
gseaplot(gsea, geneSetID = "GO:1903047",
         color.line = "blue",)
# nuclear division
gseaplot(gsea, geneSetID = "GO:0000280",
         color.line = "blue",)

## having a peak (large deviation from enrichment score of 0) at beginning
## means the process encoded by the gene ontology ID is upregulated in the
## treatment group. Peak at end of graph means the process is downregulated