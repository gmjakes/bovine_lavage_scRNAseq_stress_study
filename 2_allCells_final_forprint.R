#!/usr/bin/Rscript
#to load in singularity container, use this:
#singularity run -B $PWD/../../../ --fakeroot ../software/r4.3.2-seurat5

#load custom functions & packages
source("/pl/active/dow_lab/dylan/repos/scrna-seq/analysis-code/customFunctions_Seuratv5.R")
library(circlize)



#################################### <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
###  Set variable and load data  ### <<<<<<<<<<<<<<
#################################### <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#set output param
outName <- "20260727_allCells_MT10_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_sub_integrated.harmony"

#load in preprocessed data
  seu.obj <- readRDS("../output/s3/20260722_allCells_testflight_S3.rds")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "cellSource")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "name")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "name", metaAdd = "colz")
seu.obj <- subset(seu.obj, subset = percent.mt < 10)

seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T)

for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(
        seu.obj = seu.obj, 
        outDir = "../output/s3/", outName = paste0(outName, "_", x), 
        final.dims = 45, min.dist = 0.1, n.neighbors = 10,
        final.res = 0.6, stashID = "clusterID", algorithm = 3, 
        prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
        saveRDS = F, return_obj = T, returnFeats = T,
        features = c(
            "PTPRC", "CD3E", "CD8A", "GZMA", 
            "IL7R", "CD163", "FLT3", "HLA-DRA", 
            "CD4", "MS4A1", "CSF3R","MKI67"
        )
    )
}
saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

################################# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
###  BEGIN allCells analysis  ### <<<<<<<<<<<<<<
################################# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<


seu.obj <- readRDS("../output/s3/20260727_allCells_MT10_testflight_S3.rds")
 seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/allCells_ID_MT10.csv", groupBy = "clusterID_integrated.harmony", metaAdd = "majorID")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "cellSource")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "name")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "name", metaAdd = "colz")

#create clean seu.obj
files <- list.files(path = "../output/annotations/", pattern = ".csv", 
                    all.files = FALSE, full.names = T)
df.list <- lapply(files, read.csv, header = T)
anno.df <- do.call(rbind, df.list)
seu.obj <- AddMetaData(
    seu.obj, setNames(anno.df$majorID_sub, anno.df$X), col.name = "celltype.l3"
)
message("INFO: Number of cells prior to filter: ", ncol(seu.obj))
#Bring over B cells and cycling macrophage annotations
seu.obj$celltype.l3 <- ifelse(
    seu.obj$majorID %in% c("cycling", "Bcell", "Neutrophil", "Dendritic"), 
    as.character(seu.obj$majorID), 
    as.character(seu.obj$celltype.l3)
)
#Remove unannotated (determined to be low quality) cells
seu.obj <- subset(
    seu.obj, cells = names(seu.obj$celltype.l3[! is.na(seu.obj$celltype.l3)])
)
message("INFO: Number of cells post filter: ", ncol(seu.obj))
#Use additional metadata to add celltype.l1 and celltype.l2
ct.df <- read.csv("./metaData/ct_levels.csv")
Idents(seu.obj) <- "celltype.l3"
seu.obj <- RenameIdents(seu.obj, setNames(ct.df$celltype.l2, ct.df$celltype.l3))
seu.obj$celltype.l2 <- Idents(seu.obj)
seu.obj <- RenameIdents(seu.obj, setNames(ct.df$celltype.l1, ct.df$celltype.l2))
seu.obj$celltype.l1 <- Idents(seu.obj)

#Integrate the data again
seu.obj <- integrateData(
    seu.obj = seu.obj, dout = "../output/s2/", outName = outName, 
    runAllMethods = TRUE, vars.to.regress = "percent.mt",
    normalization.method = "LogNormalize", indReClus = T
)
#Run clsutering, UMAP, and complete data visualization
for (x in c("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(
        seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
        final.res = 0.6, algorithm = 3, stashID = "clusterID_sub", 
        final.dims = 30, min.dist = 0.3, n.neighbors = 30,
        prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
        saveRDS = F, return_obj = T, returnFeats = T,
        features = c(
            "MKI67", "CD3E", "CD8A", "GZMA", 
            "CD163", "IL23R", "KLRB1", "CD7", "IFIT3", "HLA-DRA", 
            "CD4", "BLK", "EPCAM", "IL7R", "DNAJB1","CTLA4", "IL18", "CCR4", "GATA3"
        )
    )
}
saveRDS(seu.obj, paste0("../output/s3/", outName,"_clean_S3.rds"))

#load in seu.obj and annotations
seu.obj <- readRDS("../output/s3/20260727_allCells_MT10_testflight_clean_S3.rds")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/allCells_ID_MT10_clean.csv", groupBy = "clusterID_sub_integrated.harmony", metaAdd = "majorID_sub")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "cellSource")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "name")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "name", metaAdd = "colz")

#check QC params
features <- c("nCount_RNA", "nFeature_RNA", "percent.mt")
p <- prettyFeats(seu.obj = seu.obj, reduction = reduction, nrow = 1, ncol = 3, features = features, 
                    color = "black", order = F, pt.size = 0.0000001, title.size = 18, raster = F)
ggsave(paste0("../output/", outName, "/", outName, "_QC_feats.png"), width = 9, height = 3)




#generate viln plots using harmony clusters
vilnPlots(seu.obj = seu.obj, groupBy = clusMain, outName = outName,
          outDir = paste0("../output/viln/", outName, "/"), returnViln = T, only.pos = TRUE,
           resume = F, resumeFile = paste0("../output/viln/", outName, "/", outName, "_", clusMain ,"_gene_list.csv")
         )


#generate viln plots using major cell types
vilnPlots(seu.obj = seu.obj, groupBy = "majorID_sub", outName = outName, only.pos = TRUE,
          outDir = paste0("../output/viln/", outName, "/"), returnViln = T
         )

################################# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
###  Begin Figure 1 Code  ### <<<<<<<<<<<<<<
################################# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

##Figure 1a: UMAP my harmony integrated clusters
##note that the cell type labels were added in Biorender

#Set colors
harmony_colors <- c(
    "0" = "#e602a1",  
    "1" = "#CC9600", 
    "2" = "#cf5413",
    "3" = "#cf13c6",
    "4" = "#e660c4",
    "5" = "#ab7ebf",
    "6" = "#d15a8a",
    "7" = "#e53ef7",
    "8" = "#3f95eb",
    "9" = "#43c450",
    "10" = "#FF61C3",
    "11" = "#2de03f",
    "12" = "#3b60b8",
    "13" = "#38ff9b",
    "14" = "#743e80",
    "15" = "#fc6b03",
    "16" = "#6895ff",
    "17" = "#27196e",
    "18" = "#fc1c03"
)



pi <- DimPlot(seu.obj, 
                reduction = reduction, 
                group.by = clusMain,
                 cols = harmony_colors,
                pt.size = 0.25,
                label = TRUE,
                label.box = TRUE
) + NoLegend()
p <- formatUMAP(plot = pi, smallAxes = T) 
ggsave(paste0("../output/", outName, "/", outName, "_clusMainUMAP.png"), width = 7, height = 7)


##Figure 1b: key feature plots, colors selected to distinguish markers for different major cell types
features <- c(
    "PTPRC","CD3E","CD8A", 
    "CD4","CSF3R", 
    "SELL","CD163","CD14", 
    "FLT3","KRT8",
    "MKI67","BRCA2", "HLA-DRA", "PAX5", "SIRPA"
)
titles <- c(
    "PTPRC (CD45)","CD3E","CD8A", 
    "CD4","CSF3R", 
    "SELL","CD163","CD14", "FLT3",
    "KRT8",
    "MKI67","BRCA2", "HLA-DRA", "PAX5", "SIRPA"
)
colz <- c(
    "black", "#337DFF", "#337DFF",
    "#337DFF", "#B8571B", 
    "#B8571B", "#BB33FF", "#BB33FF", "black", 
    "black", 
    "#BEFF33", "#BEFF33", "black", "#1EB77A", "black"
)
p <- prettyFeats(seu.obj = seu.obj, nrow = 5, ncol = 3, features = features, reduction = reduction,
                 color = colz, order = F, pt.size = 0.0000001, title.size = 14, titles = titles, noLegend = T)
ggsave(paste("../output/", outName, "/", outName, "_key_feats.png", sep = ""), width = 9, height = 12)


##Figure 1c: dot plot of top 5 defining features for each subset

pi <- autoDot(
    seu.integrated.obj = seu.obj, inFile = paste0("../output/viln/", outName, "/", "20260727_allCells_MT10_testflight", "_", "majorID_sub", "_gene_list.csv"), 
    groupBy = "majorID_sub", MIN_LOGFOLD_CHANGE = 0.5, MIN_PCT_CELLS_EXPR_GENE = 0.1, filterTerm = "ENSBTAG"
) + coord_flip()
ggsave(paste0("../output/", outName, "/", outName, "_autodot_major.png"), width = 8, height = 12)


################################# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
###  Begin Figure 2 Code  ### <<<<<<<<<<<<<<
################################# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

##Figure 2a: Frequency plots with edgeR
#load custom functions. Note, this is completed with edgeR version 4.2.0
source("./cusFunc.R")
#begin analysis
cellCnts <- table(seu.obj$majorID_sub, seu.obj$name)
sampleData <- read.csv("./metaData/refColz.csv") %>% 
  filter(orig.ident %in% seu.obj$orig.ident) %>% 
  select(name, cellSource) %>% 
  column_to_rownames("name") %>% 
  mutate(
    helper = factor(paste(cellSource))
  )

looper <- list(
  c1 = c("Acclimated", "Stressed"),
  c2 = c("Acclimated", "BRD"),
  c3 = c("Stressed", "BRD")
)

p <- edgeR_DA(
  seu.obj = seu.obj, groupBy = "majorID_sub", refVal = "name", 
  sampleData = sampleData, looper = looper, res_only = FALSE,
  pVal_cutoff = 0.05, FDR_cutoff = 0.1, lfc_cutoff = 0.58
)
p + facet_wrap(Var1 ~ ., scales = "fixed", nrow = 3) +
theme(
    strip.text = element_text(size = 12),
    axis.title = element_text(size = 12)
  ) +
scale_fill_manual(values = c("Acclimated" = "#004616", "Stressed" = "#821A1A", "BRD" = "#645A9F")) +
 scale_colour_manual(values = c("Acclimated" = "#004616", "Stressed" = "#821A1A", "BRD" = "#645A9F"))

ggsave(paste0("../output/", outName, "/freqPlots_cluster_Fixed.png"), width = 7, height = 7)

##Conduct differential gene expression analysis comparing each group

# Order each group so that the comparisons are appropriate
seu.obj$name <- factor(seu.obj$name, levels = c("Acc_1", "Acc_2", "Acc_3", "Acc_4", "Acc_5", "Str_1", "Str_2", "Str_3", "Str_4", "Str_5", "BRD_1", "BRD_2", "BRD_3", "BRD_4", "BRD_5"))

looper <- list(
  c1 = c("Acclimated", "Stressed"),
  c2 = c("Acclimated", "BRD"),
  c3 = c("Stressed", "BRD")
)

lapply(names(looper), function(nm){
  
  tp_conTrast <- looper[[nm]]
  
  # Select cells WITHOUT modifying original object
  cells_use <- WhichCells(
    seu.obj,
    expression = cellSource %in% tp_conTrast
  )
  
  sub.obj <- subset(seu.obj, cells = cells_use)
  
  # Set up output dir
  outDir <- paste0("../output/", outName, "/pseudoBulk/", nm, "/")
  dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
  
  # Remove old files
  files <- list.files(
    path = outDir, pattern = ".csv", full.names = TRUE
  )
  if (length(files) > 0) file.remove(files)
  
  # Pseudobulk
  createPB(
    seu.obj = sub.obj,
    groupBy = "allCells_MT10_clean",
    comp = "cellSource",
    biologicalRep = "name",
    lowFilter = TRUE,
    dwnSam = FALSE,
    clusters = NULL,
    outDir = outDir,
    layer = "counts"
  )
  
  # DE
  pseudoDEG(
    metaPWD = paste0(outDir, "allCells_MT10_clean_deg_metaData.csv"),
    padj_cutoff = 0.05,
    lfcCut = 0.58,
    strict_lfc = FALSE,
    saveAllRes = TRUE,
    paired = FALSE,
    outDir = outDir,
    outName = outName,
    idents.1_NAME = tp_conTrast[1],
    idents.2_NAME = tp_conTrast[2],
    inDir = outDir,
    title = "All cells",
    filterTerm = "ZZZZ",
    addLabs = NULL,
    mkDir = TRUE
  )
  
})

##Figure 2b: Venn Diagram of differentially expressed genes between Stressed vs Acclimated and BRD vs Acclimated comparisons

#call on filtered DEG csv file
res.df.dSTR <- read.csv(
  file = paste0("../output/", outName, "/pseudoBulk/c1/allCells_MT10_clean/20260727_allCells_MT10_testflight_cluster_allCells_MT10_clean_all_genes.csv")
)
#ensure that it is filtered by an absolute log2FC of 0.58
res.df.dSTR <- res.df.dSTR %>%
  filter(abs(log2FoldChange) > 0.58) %>%
  mutate(
    cellSource = "Stressed",
    category = paste0(cellSource, ifelse(log2FoldChange > 0, "_up", "_down"))
  )
#do the same for the other comparison
res.df.dBRD <- read.csv(
  file = paste0("../output/", outName, "/pseudoBulk/c2/allCells_MT10_clean/20260727_allCells_MT10_testflight_cluster_allCells_MT10_clean_all_genes.csv")
)
res.df.dBRD <- res.df.dBRD %>%
  filter(abs(log2FoldChange) > 0.58) %>%
  mutate(
    cellSource = "BRD",
    category = paste0(cellSource, ifelse(log2FoldChange > 0, "_up", "_down"))
  )
#bring objects together
res.df <- rbind(res.df.dSTR, res.df.dBRD)

#make the plot
groupz <- split(res.df$gene, res.df$category)
orig.names <- names(groupz)
names(groupz) <- c("BRD\n(Down)", "BRD\n(Up)", "Stress\n(Down)", "Stress\n(Up)")
#Make the plot
library(VennDiagram)
venn.diagram(
  x = groupz,
  filename = paste0("../output/", outName, "/all_venn.png"),
  fill = c(alpha("pink",0.4), alpha('hotpink',0.4), alpha('#B375F9',0.4), alpha('purple',0.4)),
  output = TRUE,
  imagetype = "png",
  fontfamily = "sans",
  cat.fontfamily = "sans",
  cat.fontface = "bold",
  cat.default.pos = "outer",
  cat.dist = c(0.235, 0.23, 0.125, 0.12),
  margin = 0.05,
  disable.logging = TRUE,
  height = 2250, 
  width = 2250
)

##Figure 2c differential gene expression by major cell type, including heat map

looper <- list(
  Stressed = c("Acclimated", "Stressed"),
  BRD = c("Acclimated", "Stressed"),
  BRDvStr = c("Stressed", "BRD")
)

lapply(names(looper), function(nm){
  
  tp_conTrast <- looper[[nm]]
  
  # Select cells WITHOUT modifying original object
  cells_use <- WhichCells(
    seu.obj,
    expression = cellSource %in% tp_conTrast
  )
  
  sub.obj <- subset(seu.obj, cells = cells_use)
  

  #Set up output dir
  outDir <- paste0("../output/", outName, "/pseudoBulk_fgsea/", nm, "/")
  dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
  
  #Remove files to avoid metadata conflicts
  files <- list.files(
    path = outDir, pattern = ".csv", all.files = FALSE, full.names = T
  )
  file.remove(files) 
    
  #Convert to pseudobulk
  createPB(
    seu.obj = sub.obj, 
       groupBy = "majorID_sub", 
      comp = "cellSource", 
    biologicalRep = "name", lowFilter = T, dwnSam = F, clusters = NULL, 
    outDir = outDir, layer = "counts"
  )
    
  #Complete DE within each major cell type
  pseudoDEG(
     metaPWD = paste0(outDir, "majorID_sub_deg_metaData.csv"),
    padj_cutoff = 0.05, lfcCut = 0.58, strict_lfc = F, saveAllRes = T,
    paired = F,
    outDir = outDir, 
    outName = outName, 
    idents.1_NAME = tp_conTrast[1], idents.2_NAME = tp_conTrast[2],
    inDir = outDir, title = "All cells", 
    filterTerm = "ZZZZ", addLabs = NULL, mkDir = T
  )
})

# Compile results
looper <-c("BRD", "Stressed")
resDE.list <- lapply(looper, function(x){
  resDE.list <- lapply(levels(seu.obj$majorID_sub), function(y){
    inFile <- paste0("../output/", outName, "/pseudoBulk_fgsea/", x, "/", y, "/", 
                     outName, "_cluster_", y, "_all_genes_full.csv")
      if(file.exists(inFile)) {
        df <- read.csv(paste0("../output/", outName, "/pseudoBulk_fgsea/", x, "/", y, 
                              "/", outName, "_cluster_", y, 
                              "_all_genes_full.csv")
                      )
        df$gs_base <- toupper(y)
        return(df)
      } else {
        df <- data.frame(t(matrix(
          ncol = 0, nrow = 8, dimnames = list(
            c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", 
              "pvalue", "padj", "gs_base")
          )
        )))
      }
  })
  resDE <- do.call(rbind, resDE.list)
  resDE$contrast <- x
  return(resDE)
})
resDE <- do.call(rbind, resDE.list)

# Heatmap of degs by cell type
cnts_mat <- resDE %>% 
  filter(padj < 0.05) %>% filter(abs(log2FoldChange) > 0.58) %>%
  mutate(
    direction = ifelse(log2FoldChange > 0, "Up", "Down"),
    grp_helper = paste(contrast, direction, sep = "-_-")
  ) %>% 
  group_by(gs_base, grp_helper) %>% 
  summarize(nRow = n()) %>% 
  pivot_wider(names_from = gs_base, values_from = nRow) %>% 
  as.matrix() %>% 
  t()
colnames(cnts_mat) <- cnts_mat[1,]
cnts_mat <- cnts_mat[-c(1),]
class(cnts_mat) <- "numeric"
cnts_mat[is.na(cnts_mat)] <- 0

#order by number of total # of DEGs
orderList <- rev(rownames(cnts_mat)[order(rowSums(cnts_mat))])
cnts_mat <- cnts_mat[match(orderList, rownames(cnts_mat)),]        

#Helper to force ordering
cnts_mat <- cnts_mat[ , colnames(cnts_mat)[order(gsub("Stressed", "1_Stressed", colnames(cnts_mat)))]]
cnts_mat <- cnts_mat[ , colnames(cnts_mat)[order(gsub("BRD", "2_BRD", colnames(cnts_mat)))]]
col_split <- unlist(lapply(colnames(cnts_mat), function(x){
  strsplit(x, split = "-_-")[[1]][1]
}))

tp_col <- setNames(
  c("#821A1A", "#645A9F"),
  c("Stressed", "BRD")
)


dir_col <- setNames(
  c("blue", "red"),
  c("Down", "Up")
)

direction <- unlist(lapply(colnames(cnts_mat), function(x){
    strsplit(x,"-_-")[[1]][2]
  }))

ha <- HeatmapAnnotation(
  Timepoint = unlist(lapply(colnames(cnts_mat), function(x){
    strsplit(x,"-_-")[[1]][1]
  })),
  Direction = direction,
  border = TRUE,
  col = list(Timepoint = tp_col, Direction = dir_col),
  show_legend = FALSE,
  show_annotation_name = FALSE
)

#Make the downregulated genes negative to give blue color
anno_mat <- cnts_mat
cnts_mat[, grep("Down", colnames(cnts_mat))] <- -cnts_mat[, grep("Down", colnames(cnts_mat))]

ht <- Heatmap(
  cnts_mat,
  name = "# of DEGs",
  cluster_rows = FALSE,
  row_title = NULL,
  top_annotation = ha,
  border_gp = gpar(col = "black"),
  row_gap = unit(3, "mm"),
  cluster_columns = FALSE,
  column_title = NULL,
  show_column_names = FALSE,
  column_gap = unit(3, "mm"),
  column_title_side = "top",
  column_names_rot = 0,
  column_names_centered = TRUE,
  heatmap_legend_param = list(
    legend_direction = "horizontal", title_position = "topleft",  
    title_gp = gpar(fontsize = 16), labels_gp = gpar(fontsize = 8), 
    legend_width = unit(6, "cm")
  ),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if(cnts_mat[i, j] > -25) {
      grid.text(sprintf("%.0f", anno_mat[i, j]), x, y, gp = gpar(fontsize = 14, col = "black"))
    } else if(cnts_mat[i, j] < -25) {
      grid.text(sprintf("%.0f", anno_mat[i, j]), x, y, gp = gpar(fontsize = 14, col = "black"))
    }
      }
)
png(file = paste0("../output/", outName, "/", outName, "_deg_heat.png"), width=2000, height=1500, res=400)
par(mfcol = c(1,1))
draw(ht, padding = unit(c(2, 12, 2, 5), "mm"), show_heatmap_legend = FALSE)
dev.off()

#Make associated legends
names(tp_col) <- c("Str vs Acc", "BRD vs Acc")
lgd1 = Legend(
  labels = names(tp_col), legend_gp = gpar(fill = tp_col), 
    title = "Contrast", ncol = 1
)
lgd2 = Legend(
  labels = names(dir_col), legend_gp = gpar(fill = dir_col), 
    title = "Direction", ncol = 1
)
pd = packLegend(lgd1, lgd2)

png(file = paste0("../output/", outName, "/", outName, "_deg_heat_legg.png"), width=2000, height=1500, res=400)
par(mfcol = c(1,1))
draw(pd)
dev.off()

##Figure 2d: fgsea plot showing HALLMARK pathway enrichment by major cell type included in the pseudobulk DEG analysis

library(fgsea)

gene_sets <- as.data.frame(msigdbr(species = "bovine", category = "H"))
gene_sets <- split(gene_sets$gene_symbol, gene_sets$gs_name)
# Complete GSEA using DEGs ID'd in each tp contrast and within each cell type
lapply(levels(seu.obj$majorID_sub), function(group){
  lapply(c("Stressed", "BRD"), function(cellSource){
    deg_res <- resDE[resDE$gs_base == toupper(group) & resDE$contrast == cellSource, ]
    ranks <- na.omit(setNames(deg_res$stat, deg_res$gene))
    fgseaRes <- fgsea(
      pathways = gene_sets, stats = ranks, minSize = 15, maxSize = 500
    )
    fgseaRes <- fgseaRes %>% mutate(
      leadingEdge = unlist(lapply(fgseaRes$leadingEdge, paste, collapse = "_")),
      cellSource = cellSource,
      gs_base = toupper(group)
    )
    write.csv(
      fgseaRes, 
      paste0("../output/", outName, "/pseudoBulk_fgsea/gsea/",  cellSource, "_", group, "HALLMARK_gseaRes.csv")
    )
  })
})

# Organize gsea results
files <- list.files(
  path = paste0("../output/", outName, "/pseudoBulk_fgsea/gsea/"), pattern = "HALLMARK_gseaRes.csv", 
  all.files = FALSE, full.names = T
)
df.list <- lapply(files, read.csv)
res.df <- do.call(rbind, df.list)
res.df <- res.df[res.df$padj < 0.05, ]
res.df$name <- paste(res.df$gs_base, res.df$cellSource, sep = "-_-")
res.df$NES <- ifelse(res.df$padj < 0.05, res.df$NES, NA)

pi <- ggplot(data = res.df[sample(1:nrow(res.df), 100),], mapping = aes(x = name, y = pathway)) + 
  facet_grid(~ . + gs_base, scales = "free", space = "free") +
  geom_tile(
    aes(fill = NES), width = 0.70, height = 0.70, color = "white", size = 0.30
  ) + 
  labs(fill = "NES", title = "GSEA HALLMARK") +  
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), 
    strip.text.x = element_text(size = 12),
    strip.text.y = element_blank(), 
    axis.text.y = element_text(size = 5), 
    strip.background = element_blank(),
    plot.title = element_text(hjust = 0), 
    plot.subtitle = element_text(hjust = 0), 
    axis.ticks = element_blank(),
    axis.text = element_text(size = 7), 
    axis.title = element_blank(), 
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white")
  ) +  
  scale_fill_gradient2(
    na.value = '#ECECED', limits=c(-3.7, 3.7), breaks=seq(-3,3,by=1), 
    low='#005295',high='#770000', mid = 'white'
  )
ggsave(paste0("../output/", outName, "/HALLMARK_gsea_heat_UMAP.png"), width = 7, height = 10)

#Plot using complexheatmap
res.df <- res.df %>%
  mutate(
    pathway = as.character(pathway),
    NES = as.numeric(NES),
    name = as.character(name)
  )
mat <- res.df %>% 
  select(pathway, NES, name) %>%
  pivot_wider(names_from = name, values_from = NES) %>%
  column_to_rownames("pathway") %>%
  as.matrix()

#Helper to force ordering
mat <- mat[ , colnames(mat)[order(gsub("Stressed", "1_Stressed", colnames(mat)))]]
col_split <- unlist(lapply(colnames(mat), function(x){
  strsplit(x, split = "-_-")[[1]][1]
}))

tp_col <- setNames(
  c("#821A1A", "#645A9F"),
  c("Stressed", "BRD")
)

tps <- unlist(lapply(colnames(mat), function(x){strsplit(x,"-_-")[[1]][2]}))

ha <- HeatmapAnnotation(
    Group = tps,
    border = TRUE,
    col = list(Group = tp_col),
    show_legend = TRUE,
    show_annotation_name = FALSE
)
  
#Remove "HALLMARKS" from term
rownames(mat) <- gsub("HALLMARK_", "", rownames(mat))
rownames(mat) <- gsub("_", " ", rownames(mat))

hc_mat <- mat
hc_mat[is.na(hc_mat)] <- 0
hc <- hclust(dist(hc_mat, "euclidean"), "complete")

ht <- Heatmap(
  mat,
  name = "NES",
  na_col = "grey",
  border_gp = gpar(col = "black"),
  column_gap = unit(3, "mm"),
  row_gap = unit(4, "mm"),
  cluster_rows = F,
  show_row_names = T,
  row_names_side = "left",
  top_annotation = ha,
  show_column_names = T,
  row_title = NULL,
  use_raster = F,
  col = circlize::colorRamp2(c(-3, 0, 3), rev(brewer.pal(n = 11, name = "RdBu")[c(1, 6, 11)])), #circlize::colorRamp2(c(-4, 0, 4), c("blue", "white", "red")),
  cluster_columns = F,
  column_split = col_split,
  row_split = cutree(hc, k = 3, h = NULL),
    row_names_gp = gpar(fontsize = 10)
)
png(file = paste0("../output/", outName, "/HALLMARK_gsea_heat_UMAP.png"), 
    width = 5000, height = 5000, res = 400)
par(mfcol = c(1, 1))         
draw(ht, padding = unit(c(5, 25, 5, 5), "mm"))
dev.off()


############################### <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
###  END allCells analysis  ### <<<<<<<<<<<<<<
############################### <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
