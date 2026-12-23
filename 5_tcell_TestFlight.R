#!/usr/bin/Rscript

#load custom functions & packages
source("/pl/active/dow_lab/dylan/repos/scrna-seq/analysis-code/customFunctions_Seuratv5.R")

######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   customize variables   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#set output param
outName <- "20260806_tcell_MT10_2.0_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Acclimated", "BRD") #code will test first vs second

#load in the proprocessed data & subset on pop of interest
# seu.obj <- readRDS("../output/s3/20250627_bov_lav_brdVSacVSst_S3.rds")
seu.obj <- readRDS("../output/s3/20260723_allCells_MT10_testflight_S3.rds")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/allCells_ID_MT10.csv", groupBy = "clusterID_integrated.harmony", metaAdd = "majorID")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "cellSource")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "orig.ident", metaAdd = "name")
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/refColz.csv", groupBy = "name", metaAdd = "colz")
seu.obj <- subset(seu.obj, subset = majorID == "Tcell")


######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T,
                         min.cell = 85, k = 85) # this exludes bov_lav_453212 and bov_lav_46425 from analysis

for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 1.0, stashID = "clusterID_sub", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("MKI67", "CD3E", "CD8A", "GZMA", 
                                        "CD163", "IL23R", "KLRB1", "CD7", "IFIT3", "HLA-DRA", 
                                        "CD4", "BLK", "EPCAM", "IL7R", "DNAJB1","CTLA4", "IL18", "CCR4", "GATA3")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

##create new outName to visualize the next qc iteration
outName <- "20260808_tcell_MT10_2.0_testflight"

#remove meyloid doublets (c9, c16), and low quality/high mitochondrial enrichment tcells (c5, c13)
seu.obj <- subset(seu.obj, invert = T, subset = clusterID_integrated.harmony %in% c(5,9,13,16))

#reintegrate the data
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T,
                         min.cell = 85, k = 85) # this exludes bov_lav_453212 and bov_lav_46425 from analysis

for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID_sub", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("MKI67", "CD3E", "CD8A", "GZMA", 
                                        "CD163", "IL23R", "KLRB1", "CD7", "IFIT3", "HLA-DRA", 
                                        "CD4", "BLK", "EPCAM", "IL7R", "DNAJB1","CTLA4", "IL18", "CCR4", "GATA3")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

##create new outName to visualize the next qc iteration. note this is the final seu.obj used for downstream analysis
outName <- "20260808_tcell_MT10_3.0_testflight"

#remove low quality tcell cluster with low gene counts (c3)
seu.obj <- subset(seu.obj, invert = T, subset = clusterID_sub_integrated.harmony %in% c(3))

#reintegrate the data
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T,
                         min.cell = 85, k = 85) # this exludes bov_lav_453212 and bov_lav_46425 from analysis



#complete data visualization
for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID_sub", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("MKI67", "CD3E", "CD8A", "GZMA", 
                                        "CD163", "IL23R", "KLRB1", "CD7", "IFIT3", "HLA-DRA", 
                                        "CD4", "BLK", "EPCAM", "IL7R", "DNAJB1","CTLA4", "IL18", "CCR4", "GATA3")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))


#redefine clusMain based upon the stashed "clusterID_sub" identity which are the final integrated harmony clusters in the seu.obj
clusMain <- "clusterID_sub_integrated.harmony"

#Create violin plots and supplementary file of defining upregulated features for each cluster using "FindAllMarkers" function
vilnPlots(seu.obj = seu.obj, groupBy = clusMain, outName = outName, only.pos = T,
          outDir = paste0("../output/viln/", outName, "/"), returnViln = T
         )
###Set annotations for the seu.obj. Note that this requires a "majorID_sub" column in the tcell_ID_MT10_3.0.csv file
seu.obj <- loadMeta(seu.obj = seu.obj, metaFile = "./metaData/tcell_ID_MT10_3.0.csv", groupBy = "clusterID_sub_integrated.harmony", metaAdd = "majorID_sub")

#Export Annotations
write.csv(seu.obj@meta.data["majorID_sub"], file = paste0("../output/annotations/", outName, "_anno.csv"))


######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   end preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<



########################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin subset analysis   ######## <<<<<<<<<<<<<<
########################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<


# Supplemental figure 4: generate dot plot of clusMain subset (corresponds to majorID_sub/harmony identities)
pi <- autoDot(
    seu.integrated.obj = seu.obj, inFile = paste0("../output/viln/", outName, "/", "20260808_tcell_MT10_3.0_testflight", "_", clusMain, "_gene_list.csv"), 
    groupBy = clusMain, MIN_LOGFOLD_CHANGE = 0.5, MIN_PCT_CELLS_EXPR_GENE = 0.1, filterTerm = "ENSBTAG"
) + coord_flip()
ggsave(paste0("../output/", outName, "/", outName, "_autodot_clusMain.png"), width = 7, height = 12)


# Figure 5a: major UMAP colored and labeled by majorID_sub/harmony identities
pi <- DimPlot(seu.obj, 
                reduction = reduction, 
                group.by = "majorID_sub",
                pt.size = 0.25,
                label = TRUE,
                label.box = TRUE
) + NoLegend()
p <- formatUMAP(plot = pi, smallAxes = T) 
ggsave(paste0("../output/", outName, "/", outName, "_majorUMAP.png"), width = 8, height = 7)



# #Figure 5b: module scoring for major cell types (note thqat GDT cells are collapsed into one module even though there are two subsets)
modulez <- list(
    "CD4 RE" = c("CD4", "FLT3LG", "CD69", "CISH", "CD3E"),
    "CD4 CM" = c("CD4", "MLLT3", "LEF1", "IL7R", "CD3E"),
    "CD8" = c("CD8A", "GZMA", "CCL5", "CD96","CD3E"),
    "T HSP" = c("DNAJB1", "HSPA6", "ZFAND2A", "DNAJA4", "BAG3"),
    "T reg" = c("CTLA4", "FOXP3", "MYO1E", "CD4", "CD3E"), 
    "GDT" = c("WC1.3", "IL23R", "BLK", "CTSW", "CD3E"),
    "NKT" = c("NKG2A.1", "CD244", "NKG7", "CD8A", "CD3E"),
    "cycling" = c("TOP2A", "MKI67", "BRCA2", "CENPF", "TPX2"),
    "NK" = c("KLRB1", "KLRF1", "NCR1", "NKG2A", "KLRI1"),
    "IFN signature" = c("MX1", "IFIT3", "IFIT1", "IFI44", "ISG20", "IRF7")
                )

#run module score
seu.obj <- AddModuleScore(seu.obj,
                          features = modulez,
                         name = "_score")
names(seu.obj@meta.data)[grep("_score", names(seu.obj@meta.data))] <- names(modulez)

#plot the results of enrichment scores
features <- names(modulez)
ecScores <- majorDot(seu.obj = seu.obj, groupBy = clusMain,
                     features = rev(features)
                    ) + coord_flip() + theme(plot.margin = margin(3, 0, 3, 0, "pt"),
                                             axis.text.y=element_text(size=10),
                                                                   axis.title = element_blank(),
                                                                   legend.position = "right",
                                                                   legend.direction = "vertical",
                                                                   axis.text.x = element_text(angle=0, hjust = 0.5)
                                            ) + scale_y_discrete(position = "right") + scale_colour_continuous(name="Enrichment score", type = "viridis")

ggsave(paste("../output/", outName, "/", outName, "_dotPlot_ecScores.png", sep = ""), width = 6,height=4)

#plot indivdual members of each term
modulez <- c(list("Enrichment score" = names(modulez)), modulez)
labelz <- as.data.frame(names(modulez))
colnames(labelz) <- "labz"
labelz$modLen <- unname(unlist(lapply(modulez, length)))
cntr <- 0
plots <- lapply(modulez, function(x){
    cntr <<- cntr+1
    labz.df <- labelz[cntr,]

    majorDot(seu.obj = seu.obj, groupBy = clusMain,
                     features = rev(unname(unlist(x)))
                    ) + theme(axis.text.x = element_blank(),
                                                          axis.ticks = element_blank(),
                                                          legend.position = "right",
                                                                   legend.direction = "vertical",
                                                          axis.title = element_blank(),
                                                          plot.margin = margin(3, 0, 3, 0, "pt")
                                                         ) + scale_colour_distiller(palette = "RdYlBu", name='Average\nexpression', limits = c(-2.5,2.5)) + 
    geom_text(data = labz.df, aes(label = labz, y = 12.85, x = (modLen+1)/2),
             angle = 270, vjust = 0.5, hjust=0.5, size = 12*0.36) + coord_flip(ylim = c(1,12.75), clip = "off") + annotate("segment", x = -Inf, y = 12.5, xend = Inf, yend = 12.5, lineend = "round", linejoin = "bevel", linetype ="solid", colour = "grey70", alpha = 0.7,size = 0.5)
    
})

#get all the plots together
    patch <- area()
    nrow <- length(modulez)
    ncol <- 1
    counter=0
    for (i in 1:nrow) {
        for (x in 1:ncol) {
                patch <- append(patch, area(t = i, l = x, b = i, r = x))
        }
    }

#change to the color of the module scores for visual distinction & plot final
plots$`Enrichment score` <- plots$`Enrichment score` + theme(axis.text.x = element_text(angle=0, hjust = 0.5)
                            ) + scale_y_discrete(position = "right") + scale_colour_viridis() + guides(color = guide_colorbar(title = 'Module\nscore'), limits = c(-2.5,2.5))

p <- Reduce( `+`, plots ) +  plot_layout(guides = "collect", design = patch, 
                                                                             height = unname(unlist(lapply(modulez, length)))/sum(unname(unlist(lapply(modulez, length)))))

ggsave(paste("../output/", outName, "/", outName, "_dotPlot_ecScores_2.png", sep = ""), width = 3.5,height=7.25, scale = 2)




## Figure 5c: Frequency plots with edgeR
groupBy <- "majorID_sub"
refVal <- "name"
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

ggsave(paste0("../output/", outName, "/freqPlots_cluster_Fixed_tcell.png"), width = 10, height = 7)


##Figure 5d volcano plot distinguishing the T_HSP cluster from all other T cell/NK cell clusters

p_volc <- btwnClusDEG(
    seu.obj = seu.obj, groupBy = clusMain, idents.1 = "3", idents.2 = NULL, filterTerm = "^ENSBTAG",
        bioRep = "name", padj_cutoff = 0.05, lfcCut = 1, labSize = 4.5, strict_lfc = T, 
        minCells = 5, outDir = paste0("../output/", outName, "/"), title = paste0("T_HSP", " VS Tcells"), 
        idents.1_NAME = "T_HSP", idents.2_NAME = "tcell", returnVolc = T, 
        doLinDEG = F, paired = T, addLabs = NULL, lowFilter = T, dwnSam = F, setSeed = 24
       )

##Figure 5e DEG analysis for each majorID_sub harmony cluster, FGSEA heatmap

looper <- list(
  Stressed = c("Stressed", "Acclimated"),
  BRD = c("BRD", "Acclimated"),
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

##complete gene set enrichment analysis with fgsea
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
pi <- ggplot(
  data = res.df[sample(1:nrow(res.df), min(100, nrow(res.df))),],
  mapping = aes(x = name, y = pathway)
) + 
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