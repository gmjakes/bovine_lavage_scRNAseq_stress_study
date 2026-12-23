#!/usr/bin/Rscript

#load custom functions & packages
source("/pl/active/dow_lab/dylan/repos/scrna-seq/analysis-code/customFunctions_Seuratv5.R")
library(scProportionTest)
# source("./cusFunc.R")

######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

##Note: for the preprocessing steps, I have reproduced this code so that users can visualize each of seurat objects as I was generating them iteratively through the QC process. Each iteration has a very brief description of why specific clusters were removed for QC purposes. Please feel free to reach out if you have questions on why a specific cluster of cells was filtered from downstream analysis

#########Iteration 1############
#set output param
outName <- "20260723_mac_MT10_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Stressed", "Acclimated") #code will test first vs second

#load in the proprocessed data & subset on pop of interest
seu.obj <- readRDS("../output/s3/20260723_allCells_MT10_testflight_S3.rds")
seu.obj <- subset(seu.obj, subset = majorID == "Macrophage")

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T)

#complete data visualization
for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("PTPRC", "CD3E", "CD163", "CD14", 
                                        "CD40", "EPCAM", "ND4", "HLA-DRA", 
                                        "JCHAIN", "MYO1E", "CXCL2","CD69")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))


#########Iteration 2############
#set output param
outName <- "20260803_mac_MT10_cleaned_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Stressed", "Acclimated") #code will test first vs second

#load in the proprocessed data & subset on pop of interest
seu.obj <- readRDS("../output/s3/20260723_mac_MT10_testflight_S3.rds")
seu.obj <- subset(seu.obj, invert = T, subset = clusterID_integrated.harmony %in% c(12,13,7))

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T)

#complete data visualization
for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("PTPRC", "CD3E", "CD163", "CD14", 
                                        "CD40", "EPCAM", "ND4", "HLA-DRA", 
                                        "JCHAIN", "MYO1E", "CXCL2","CD69")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

#########Iteration 3############

#set output param
outName <- "20260807_mac_MT10_cleaned_2.0_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Stressed", "Acclimated") #code will test first vs second

#load in the proprocessed data & subset on pop of interest
seu.obj <- readRDS("../output/s3/20260803_mac_MT10_cleaned_testflight_S3.rds")
seu.obj <- subset(seu.obj, invert = T, subset = clusterID_integrated.harmony %in% c(12,6))

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T)

#complete data visualization
for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("PTPRC", "CD3E", "CD163", "CD14", 
                                        "CD40", "EPCAM", "ND4", "HLA-DRA", 
                                        "JCHAIN", "MYO1E", "CXCL2","CD69")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

#########Iteration 4 (final iteration)############

#set output param
outName <- "20260808_mac_MT10_cleaned_3.0_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Stressed", "Acclimated") #code will test first vs second


#load in the proprocessed data & subset on pop of interest
seu.obj <- readRDS("../output/s3/20260807_mac_MT10_cleaned_2.0_testflight_S3.rds")
seu.obj <- subset(seu.obj, invert = T, subset = clusterID_integrated.harmony %in% c(6))

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(seu.obj = seu.obj, dout = "../output/s2/", outName = outName,
                         runAllMethods = TRUE, normalization.method = "LogNormalize", indReClus = T)

#complete data visualization
for (x in list("integrated.cca", "integrated.harmony", "integrated.joint", "integrated.rcpa")) {
    seu.obj <- dataVisUMAP(seu.obj = seu.obj, outDir = "../output/s3/", outName = paste0(outName, "_", x), 
                           final.dims = 30, final.res = 0.6, stashID = "clusterID", algorithm = 3, min.dist = 0.3, n.neighbors = 30,
                           prefix = "RNA_snn_res.", assay = "RNA", reduction = x,
                           saveRDS = F, return_obj = T, returnFeats = T,
                           features = c("PTPRC", "CD3E", "CD163", "CD14", 
                                        "CD40", "EPCAM", "ND4", "HLA-DRA", 
                                        "JCHAIN", "MYO1E", "CXCL2","CD69")
                          )
}

saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))


# #generate viln plots using harmony clusters
vilnPlots(seu.obj = seu.obj, groupBy = "clusterID_integrated.harmony", outName = outName, only.pos = T,
          outDir = paste0("../output/viln/", outName, "/"), returnViln = T
         )


######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   end preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<



########################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin subset analysis   ######## <<<<<<<<<<<<<<
########################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#set output param
outName <- "20260808_mac_MT10_cleaned_3.0_testflight"
reduction <- "umap.integrated.harmony"
reduction2 <- "integrated.harmony" 
clusMain <- "clusterID_integrated.harmony"
contrast <- c("Stressed", "Acclimated") #code will test first vs second

##Figure 4a UMAP by majorID_sub
pi <- DimPlot(seu.obj, 
                reduction = reduction, 
                group.by = "majorID_sub",
#                 cols = colArray$newCol,
                pt.size = 0.25,
                label = TRUE,
                label.box = TRUE
) + NoLegend()
p <- formatUMAP(plot = pi, smallAxes = T) 
ggsave(paste0("../output/", outName, "/", outName, "_majorID_subUMAP.png"), width = 7, height = 7)

#Figure 4b: Key feature plots
features <- c("SIRPA","CD163", 
                "CSF3R","VCAN","ITGAM","SELL", "IFIT3", 
                "EPCAM","CD36","MYO1E", 
                "HLA-DRA","TNF",
                "CD40", "LGR4", "ALOX5AP")
p <- prettyFeats(seu.obj = seu.obj, nrow = 6, ncol = 3, title.size = 14, features = features, order = F, legJust = "top", reduction = reduction) 
ggsave(paste0("../output/", outName, "/", outName, "_featPlots.png"), width = 9, height = 15)

#Figure 4c: Differential abundance of macrophage subpopulations with edgeR
#load in custom function
source("./cusFunc.R")

#begin analysis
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

ggsave(paste0("../output/", outName, "/freqPlots_cluster_Fixed_majorID_sub.png"), width = 12, height = 7)

#Figure 4d: dotplot heat map of SPM_AM pathways

 modulez <- list("Leukotriene Biosynthesis" = c("ALOX5", "ALOX5AP", "GGT2P", "GGT3P", "GGT6", "GGTA1", "GGTLC1", "GGTLC2", "GGTLC3", "LTA4H", "NCF1", "MGST2", "MGST3", "PLA2G1B", "PLA2G4A", "PRG3", "SYK"),
                "Prostaglandin Response" = c("ADCY6", "AKT1", "CCR7", "GNG2", "OXT", "PRKCE", "TGFBR3", "TNFSF4", "SCN11A"),
                "Lipoxin Metabolism" = c("ALOX12", "ALOX15", "ALOX15B", "ALOX5", "CYP4F3", "PTGR1"),
                "M2_SPM_AM" = c("ALOX5AP", "ALOX5", "LTA4H", "PTGR1", "PRKCE")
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

ggsave(paste("../output/", outName, "/", outName, "_dotPlot_ecScores_SPM1.png", sep = ""), width = 6,height=6)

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
    geom_text(data = labz.df, aes(label = labz, y = 11.85, x = (modLen+1)/2),
             angle = 270, vjust = 0.5, hjust=0.5, size = 12*0.36) + coord_flip(ylim = c(1,11.75), clip = "off") + annotate("segment", x = -Inf, y = 11.5, xend = Inf, yend = 11.5, lineend = "round", linejoin = "bevel", linetype ="solid", colour = "grey70", alpha = 0.7,size = 0.5)
    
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

ggsave(paste("../output/", outName, "/", outName, "_dotPlot_ecScores_SPM2.png", sep = ""), width = 3.5,height=7.25, scale = 2)

#######Figures 4e and f code can be found in the 8_cellchat_TestFlight.R analysis#######

##Supplemental Figure 2: Cluster markers used to define macrophage subsets

modulez <- list("Monocyte" = c("CD14", "CSF3R", "ITGAM", "NOS2","VCAN"),
                "Interstital" = c("HLA-DRA", "ITGAM", "MERTK", "FCGR1A", "CD163", "MYO1E"),
                "PAN_AM" = c("CD163", "MARCO", "MERTK", "SIRPA", "FCGR1A"),
                "M1_AM" = c("CD40", "TNF", "IL7R", "CXCL10", "NFKB1", "IL1B", "HIF1A"),
                "M2_Surf_AM" = c("CD36", "CD24", "CPT1A", "ABCG1", "CEBPA", "EPCAM"),
                "M2_SPM_AM" = c("ALOX5AP", "ALOX5", "LTA4H", "PTGR1", "CYP2D6"),
                "WNT_AM" = c("EGFR", "MRC1", "LGR4", "YAP1", "SCEL", "WNT5B"),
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
    geom_text(data = labz.df, aes(label = labz, y = 10.85, x = (modLen+1)/2),
             angle = 270, vjust = 0.5, hjust=0.5, size = 12*0.36) + coord_flip(ylim = c(1,10.75), clip = "off") + annotate("segment", x = -Inf, y = 10.5, xend = Inf, yend = 10.5, lineend = "round", linejoin = "bevel", linetype ="solid", colour = "grey70", alpha = 0.7,size = 0.5)
    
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



##Supplemental Figure 3 code

##########Correlation between Macrophage cluster proportions and Neutrophil cellular proportions############################
##Note that this is subseting on proportions in the macrophage seu.obj, and the neutrophil proportions from the allCells seu.obj are loaded in as a separate data frame. Spearman correlation is used, as the data are skewed. p value and R-squared are plotted, and adjusted p value (BH) is saved in the correlation metrics CSV file. Can subset on specific animals/experimental groups in the commented code, but with the small sample size, it is probably best to keep all animals.
##full disclosure, this code was generated with help from ChatGPT, as indicated in the methods section of the manuscript

#load in neutrophil proportions by sample, generated from the allCells seurat analysis
df <- read.csv("../output/073025_allCells_MT10/073025_allCells_MT10_proportions.csv", row.names = 1)

neut_df <- data.frame(
  name = rownames(df),
  neut_prop = df$Neutrophil
)

library(dplyr)

mac_props <- seu.obj@meta.data %>%
  group_by(name, majorID_sub) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(name) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

library(ggplot2)

results_list <- list()

clusters <- unique(mac_props$majorID_sub)

for (clust in clusters) {

  # Subset one cluster
  clust_df <- mac_props %>%
    filter(majorID_sub == clust) %>%
    select(name, mac_prop = prop)
    
    
    merged_df <- inner_join(clust_df, neut_df, by = "name")
    group_df <- seu.obj@meta.data %>%
  select(name, cellSource) %>%
  distinct()
    merged_df <- merged_df %>%
  left_join(group_df, by = "name")

  # Correlation test (spearman)
  cor_test <- cor.test(merged_df$mac_prop,
                       merged_df$neut_prop,
                       method = "spearman")

  r_value <- cor_test$estimate
  r_squared <- r_value^2
  p_value <- cor_test$p.value

  # Store results
  results_list[[as.character(clust)]] <- data.frame(
    cluster = clust,
    r = r_value,
    r_squared = r_squared,
    p_value = p_value
  )

  # Plot
 my_colors <- c(
  "Stressed" = "#821A1A",  # blue-green
  "BRD" = "#645A9F",  # purple-pink (you could also use #C77CFF)
  "Acclimated"    = "#004616"   # gold
)
    
   
    p <- ggplot(merged_df, aes(x = neut_prop, y = mac_prop)) +
    geom_point(aes(color = cellSource), size = 3) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    scale_color_manual(values = my_colors) +
  theme_classic() +
    labs(
      title = paste("Macrophage Cluster", clust),
      color = "Experimental Group",
        x = "Neutrophil Proportion",
      y = "Macrophage Cluster Proportion"
    ) +
#     annotate("text",
#              x = max(merged_df$neut_prop),
#              y = max(merged_df$mac_prop),
#              hjust = 1,
#              label = paste0("R\u00B2 = ", round(r_squared, 3),
#                             "\np = ", signif(p_value, 3))) +
    annotate("text",
         x = max(merged_df$neut_prop) * 0.7,
         y = max(merged_df$mac_prop) * 0.8,
         hjust = 0,
         label = paste0("R\u00B2 = ", round(r_squared, 3),
                        "\np = ", signif(p_value, 3))) +
    theme_classic()

  # Save plot
  ggsave(filename = paste0("../output/", outName, "/All_Cor/", outName, "cluster_", clust, "_color_correlation.png"),
         plot = p,
         width = 6,
         height = 5)
}

cor_results <- bind_rows(results_list)
cor_results$padj <- p.adjust(cor_results$p_value, method = "BH")

write.csv(cor_results,
          file = paste0("../output/", outName, "/All_Cor/", outName, "_macrophage_neutrophil_correlations.csv"),
          row.names = FALSE)