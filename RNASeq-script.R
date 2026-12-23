
##### MAKE SURE TO READ EVERY LINE OF CODE FOR PLACEHOLDER WORDS AND SYNTAX ERRORS

library(DESeq2)
library(gplots)
library(ggplot2)
library(RColorBrewer)
library(genefilter)
library(pheatmap)
library(PoiClaClu)
library(AnnotationDbi)
library(org.Hs.eg.db)      # this is only for humans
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

directory <- "C:/Users/izzyw/OneDrive/Desktop/RProjects/  LOREM IPSUM    "

## replace with accessing and modifying raw csv or txt data

condition <- c("  LOREM IPSUM    ")

## use DESeqDataSetFromHTSeqCount for HTSeq inputs
dataSet <- DESeqDataSetFromMatrix(countData = #   LOREM IPSUM    ,
                                  design = ~ condition,
                                  colData = data.frame(condition))
head(dataSet)
dataSet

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
          file = paste0(directory, "/results.csv"))

## log2FoldChange is base 2 logarithm of the ratio of expression levels 
## of treated/control SINCE CONTROL IS THE FIRST TERM IN THE "condition" VECTOR 
## AND IS THEREFORE THE BASELINE REFERENCE

## blue is significant difference in expression, grey is insignificant
plotMA(results, alpha = 0.0001, xlim = c(1e+01, 1e+06), ylim = c(-4, 4))

## histogram of adjusted p-values
hist(results$padj[results$baseMean > 1])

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
plotPCA(rlogDataSet, intgroup = "condition")

## DO NOT USE TRANSFORMED DATA FOR ENHANCED VOLCANO
EnhancedVolcano(results, 
                lab = rownames(results),
                x = "log2FoldChange", y = "padj",
                pCutoff = 0.05,
                FCcutoff = 2, 
                labSize = 3.0,
                title = "  LOREM IPSUM    ",
                titleLabSize = 16,
                axisLabSize = 12)

## high log2 fold change means treatment cells upregulate that gene, vv
sigGenes <- results[which(results$padj < 0.005), ]
write.csv(as.data.frame(sigGenes), 
          file = paste0(directory, "/sigGenes.csv"))
head(sigGenes[order(sigGenes$log2FoldChange), ])
tail(sigGenes[order(sigGenes$log2FoldChange), ])

## genes that are downregulated in treatment group:
par(mfrow = c(1, 1))
#    LOREM IPSUM   _plot <- plotCounts(analyzedDataSet, 
           gene = "   LOREM IPSUM    ",
           intgroup = "condition",
           returnData = TRUE)

#    LOREM IPSUM    _box_scatter <- ggplot(   LOREM IPSUM    _plot, aes(x = condition, 
                        y = count,
                        fill = condition)) +
  geom_boxplot(outlier.shape = NA) +
  theme_light() +
  geom_point(size = 3, position = position_jitterdodge(),
             alpha = 0.5) +
  scale_y_log10() +
  labs(title = "   LOREM IPSUM    ")
#    LOREM IPSUM    _box_scatter  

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
sigGenesNames <- rownames(results)[which(results$padj < 10e-10)]
difExGenes <- rlogCounts[sigGenesNames,]

pheatmap(difExGenes, scale = "row",
         clustering_distance_rows = "correlation",
         main = "Differentially expressed genes in control vs    LOREM IPSUM    ")

## gene ontology from cluster profiler package, needs ENSEMBL ID's
ensembl <- useEnsembl(biomart="ensembl", dataset="   LOREM IPSUM    ")
sig_ensembl_ids <- getBM(attributes = c("ensembl_gene_id", "   LOREM IPSUM    "),
                     filters = "   LOREM IPSUM    ",
                     values = sigGenesNames,
                     mart = ensembl)
sig_ensembl_ids <- as.character(sig_ensembl_ids$ensembl_gene_id)
eGO <- enrichGO(gene = sig_ensembl_ids,
                universe = as.character(countMatrix$Gene.ID),
                keyType = "ENSEMBL",
                OrgDb = org.Hs.eg.db     # or animal equivalent,
                ont = "BP",
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05,
                readable = TRUE)
eGODataFrame <- data.frame(eGO)
head(eGODataFrame)
write.csv(eGODataFrame, "gene_ontology_results.csv")

## gene ontology dot plots, bar plots, and web plots
dotplot(eGO, showCategory = 25)
plot(barplot(eGO, showCategory = 25))
goplot(eGO)

eGO2 <- pairwise_termsim(eGO)
emapplot(eGO2, showCategory = 25)


## KEGG gene ontology (literally the same thing), needs ENTREZ ID's
sigEntrez <- bitr(sigGenesNames,
                fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)   %   # or animal equivalent, remove the percent sign
sigEntrezVector <- as.character(sigEntrez$ENTREZID)
kegg <- enrichKEGG(gene = sigEntrezVector,
                   organism = '   LOREM IPSUM    ',
                   pvalueCutoff = 0.05)
head(kegg)

sigL2FC <- sigGenes$log2FoldChange
names(sigL2FC) <- sigEntrezVector

## pathway diagram png for    LOREM IPSUM     signalling pathway
#    LOREM IPSUM    <- pathview(gene.data = sigL2FC,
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
                  OrgDb = org.Hs.eg.db)    %  # or animal equivalent, remove percent sign
names(statList) <- statEntrez$ENTREZID
statList <- statList[-(2316:2340)]
gsea <- gseGO(statList,
              ont = "BP",
              keyType = "ENTREZID",
              OrgDb = "org.Hs.eg.db"       # or animal equivalent,
              eps = 1e-300)
head(gsea)
## for the geneSetID parameter, use the GENE ONTOLOGY ID'S returned by gseGO()
## example below is for neutrophil migration
gseaplot(gsea, geneSetID = "    LOREM IPSUM    ",
         color.line = "blue",)
## having a peak (large deviation from enrichment score of 0) at beginning
## means the process encoded by the gene ontology ID is upregulated in the
## treatment group. Peak at end of graph means the process is downregulated