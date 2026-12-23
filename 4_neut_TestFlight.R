#!/usr/bin/Rscript

#load custom functions & packages
source("/pl/active/dow_lab/dylan/repos/scrna-seq/analysis-code/customFunctions_Seuratv5.R")

######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   customize variables   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#set output param
outName <- "neut_MT10_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Stressed", "Acclimated") #code will test first vs second

#load in the proprocessed data & subset on pop of interest
seu.obj <- readRDS("../output/s3/allCells_MT1_S3.rds")
seu.obj <- cleanMeta(seu.obj)
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/allCells_ID.csv", groupBy = "clusterID_integrated.harmony", metaAdd = "majorID")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "cellSource")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "name")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "name", metaAdd = "colz")
seu.obj <- subset(seu.obj, subset = majorID == "Neutrophil") #specify subset of interest

######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName, 
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T,
                         k = 30, min.cell = 30)

#complete data visualization
for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("PTPRC", "HLA-DRA", "SELL", "ITGAM", "ICAM1", "IFIT3",  "FAS", "BRSV-D1P01-gp01", "IL7R", "CD3E", "JCHAIN",  
                                        "CD163")
                          )
}
 saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   end preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<



########################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin subset analysis   ######## <<<<<<<<<<<<<<
########################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#load in data and metadata
seu.obj <- readRDS("../output/s3/neut_MT10_S3.rds")


##Figure 7a: Neutrophil UMAP

pi <- DimPlot(seu.obj, 
                reduction = reduction, 
                group.by = clusMain,
                pt.size = 0.25,
                label = TRUE,
                label.box = TRUE
) + NoLegend()
p <- formatUMAP(plot = pi, smallAxes = T) 
ggsave(paste0("../output/", outName, "/", outName, "_clusMainUMAP.png"), width = 8, height = 7)

#set identities based upon BRSV positivity before plotting
seu.obj$percent.viral <- PercentageFeatureSet(seu.obj, features = rownames(seu.obj)[grep("BRSV", rownames(seu.obj))])
seu.obj$infect.status <- as.factor(ifelse(seu.obj$percent.viral > 0, "BRSV+", "Other"))
seu.obj$infect.status <- as.factor(
  ifelse(
    seu.obj$percent.viral > 0,
    "BRSV+",
    ifelse(
      seu.obj$cellSource == "Stressed",
      "Other_Stressed",
      "Other_BRD"
    )
  )
)


#Figure 7b: violin plot of BRSV genes

colz2 <- c("Acclimated" = "#004616", "Stressed" = "#821A1A", "BRD" = "#645A9F")
    seu.obj$cellSource <- factor(
  seu.obj$cellSource,
  levels = c("Acclimated", "Stressed", "BRD")
)

pi <- VlnPlot(
      object = seu.obj,
      pt.size = 0,
      same.y.lims = T,
      flip = T,
      split.by = "cellSource",
      group.by = clusMain,
      fill.by = "ident",
         cols = colz2,
      stack = TRUE,
      combine = FALSE,
      features = rownames(seu.obj)[grep("BRSV", rownames(seu.obj))]
  ) + NoLegend() + theme(axis.title.x = element_blank(),
                         axis.title.y.right = element_blank())

  ggsave(paste0("../output/", outName, "/","BRSV_viln_cell.l2.png"), height = 5, width = 4)

#Figure 7c: Differential gene expression comparing BRSV+ neutrophils with Stressed calf neutrophils
p_volc <- btwnClusDEG(
    seu.obj = seu.obj, groupBy = "infect.status", idents.1 = "BRSV+", idents.2 = "Other_Stressed",
    bioRep = "name", padj_cutoff = 0.1, lfcCut = 0.58, labSize = 4.5, strict_lfc = F, featuresToExclude = rownames(seu.obj)[grep("ENSBTA", rownames(seu.obj))], 
    minCells = 5, outDir = paste0("../output/", outName, "/"), title = "BRSV+ VS Stressed Neutrophils", 
    idents.1_NAME = "BRSV+", idents.2_NAME = "Stressed Neutrophils", returnVolc = T, 
    doLinDEG = F, paired = F, addLabs = NULL, lowFilter = T, dwnSam = F, setSeed = 24
   )

#Figure 7d: GSEA of BRSV+ vs Stressed neutrophil differential gene expression
genes <- read.csv("../output/neut_MT10/BRSV+_vs_Stressed_Neutrophils_all_genes.csv")
genes <- genes[order(genes$log2FoldChange),]
upGenes <- genes %>% filter(log2FoldChange > 1) %>% pull(gene)
dwnGenes <- genes %>% filter(log2FoldChange < 1) %>% pull(gene)
plotGSEA(geneList = upGenes, geneListDwn = dwnGenes, category = "C5", species = "bovine", termsTOplot = 16, subcategory = "GO:BP",
               upCol = "red", dwnCol = "blue", size = 4, upOnly = F,
               saveRes = paste0("../output/", outName, "/BRSV+vSTR_GOBPgsea.csv")
 )
 ggsave(paste0("../output/", outName, "/BRSV+vSTR_gseaGOBP.png"), width = 10, height = 7)

##############Supplemental figure 6###########################
##BRSV+ highlight
seu.obj$percent.viral <- PercentageFeatureSet(seu.obj, features = rownames(seu.obj)[grep("BRSV", rownames(seu.obj))])
seu.obj$infect.status <- as.factor(ifelse(seu.obj$percent.viral > 0, "BRSV+", "Other"))
Idents(seu.obj) <- "infect.status"
pi <- DimPlot(seu.obj, 
              reduction = reduction, 
              cells.highlight = WhichCells(seu.obj, idents = "BRSV+"),
              cols.highlight = "#f22e9d",
              pt.size = 0.5,
              label = T,
              label.box = T,
              shuffle = T
) + ggtitle("BRSV+ cells") + labs(colour= "BRSV Status") + theme(legend.position = "side", 
                                                            legend.direction = "horizontal",
                                                            legend.title=element_text(size=8)
                                                            ) + guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2)))
ggsave(paste("../output/", outName, "/", "InfectedHighlight_gt2.png", sep = ""), width = 7, height = 7)


##Bar plot of major cell clusters
genes.use <- rownames(seu.obj)[grep("BRSV", rownames(seu.obj))]
# Keep only genes present
genes.use <- intersect(genes.use, rownames(seu.obj))
# Expression matrix
expr <- GetAssayData(seu.obj, layer = "data")[genes.use, ]
# Positive if any gene > 0
cell.pos <- Matrix::colSums(expr > 0) > 0
df <- data.frame(
  cluster = seu.obj$clusterID_integrated.harmony,
  positive = cell.pos
)
library(dplyr)
plot.df <- df %>%
  group_by(cluster) %>%
  summarise(n_positive = sum(positive),
            n_total = n(),
            pct_positive = 100 * n_positive / n_total)
library(ggplot2)
ggplot(plot.df,
       aes(x = reorder(cluster, pct_positive),
           y = pct_positive)) +
  geom_col() +
  coord_flip() +
  ylab("% positive cells") +
  xlab("Cluster")
ggsave(paste("../output/", outName, "/", "BRSV_bar_plot.png", sep = ""), width = 7, height = 7)


##Differential gene expression analysis for BRSV high vs all other neutrophil clusters
p_volc <- btwnClusDEG(
        seu.obj = seu.obj, groupBy = clusMain, idents.1 = c("4", "5"), idents.2 = NULL,
        bioRep = "name", padj_cutoff = 0.05, lfcCut = 1, labSize = 4.5, strict_lfc = T, 
        minCells = 5, outDir = paste0("../output/", outName, "/"), title = paste0("BRSV_high", "_VS_otherNeuts"), 
        idents.1_NAME = "BRSV_high", idents.2_NAME = "Other Neutrophils", returnVolc = T, 
        doLinDEG = F, paired = T, addLabs = NULL, lowFilter = T, dwnSam = F, setSeed = 24
       )

## Gene set enrichment plot for DEGs from BRSV high clusters vs all other neutrophil clusters
genes <- read.csv("../output/neut_MT10/BRSV_high_vs_Other_Neutrophils_all_genes.csv")
genes <- genes[order(genes$log2FoldChange),]
upGenes <- genes %>% filter(log2FoldChange > 1) %>% pull(gene)
dwnGenes <- genes %>% filter(log2FoldChange < 1) %>% pull(gene)
plotGSEA(geneList = upGenes, geneListDwn = dwnGenes, category = "C5", species = "bovine", termsTOplot = 16, subcategory = "GO:BP",
               upCol = "red", dwnCol = "blue", size = 4, upOnly = F,
               saveRes = paste0("../output/", outName, "/BRSV_high_GOBPgsea.csv")
 )
 ggsave(paste0("../output/", outName, "/BRSV_high_gseaGOBP.png"), width = 10, height = 7)