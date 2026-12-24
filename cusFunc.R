#!/usr/bin/Rscript
# source("./cusFunc.R")

#load custom functions & packages
library(spatstat.explore)
source("/pl/active/dow_lab/dylan/repos/scrna-seq/analysis-code/customFunctions_Seuratv5.R")
library(edgeR)
library(fgsea)

### GLMM DA apporach
edgeR_DA <- function(
  seu.obj,
  groupBy = "majorID",
  refVal = "orig.ident",
  comp = "cellSource", 
  sampleData = NULL,
  looper = NULL,
  res_only = FALSE,
  FDR_cutoff = 0.05,
  pVal_cutoff = 0.05,
  lfc_cutoff = 0.58
) {
  res.list <- lapply(looper, function(x){
    
    # Filter data
    sampleData <- filter(sampleData, helper %in% x)
    cellCnts <- table(seu.obj@meta.data[[groupBy]], seu.obj@meta.data[[refVal]])
    cellCnts <- cellCnts[ , rownames(sampleData)]
    #cellCnts <- cellCnts[rowSums(cellCnts == 0) == 0, ] # Only use clusters present in all horses
    
    # Set up edgeR - could make more robust
    dge <- DGEList(counts = cellCnts, samples = sampleData)
    cellSource <- as.factor(sampleData$cellSource)
    name <- as.factor(sampleData$name)
    design <- model.matrix(~ cellSource)
    
    # Run stats and extract res
    dge <- estimateDisp(dge, design, trend = "none")
    fit <- glmQLFit(dge, design, robust = TRUE, abundance.trend = FALSE)
    res <- glmQLFTest(fit, coef = ncol(design))
    summary(decideTests(res))
    res.df <- as.data.frame(topTags(res, n = nrow(cellCnts))) %>%
      rownames_to_column()
    res.df$contrast <- paste(rev(x), collapse = "_VS_")
    
    # Get sample level data
#     seu.obj.sub <- subset(seu.obj, subset = name %in% colnames(cellCnts))
#     seu.obj.sub@meta.data[ , refVal] <- droplevels(as.factor(seu.obj.sub@meta.data[ , refVal]))
#     res.list <- lapply(levels(seu.obj.sub@meta.data[ , "name"]), function(y){
#       seu.obj.sub <- subset(seu.obj.sub, subset = name == y)
#       seu.obj.sub@meta.data[ , "name"] <- droplevels(seu.obj.sub@meta.data[ , "name"])
#       if(length(levels(droplevels(seu.obj.sub@meta.data[,"cellSource"]))) > 1) {
#         fq <- as.data.frame(
#           prop.table(
#             table(
#               seu.obj.sub@meta.data[[groupBy]], 
#               droplevels(seu.obj.sub@meta.data[ , "cellSource"])
#             ), 2) * 100
#         ) %>% pivot_wider(names_from = Var2, values_from = Freq)
#         fq$log2FC <- unlist(unname(as.list(log2(fq[ ,3]) - log2(fq[ ,2]))))
#         fq <- as.data.frame(fq[ ,-c(2,3)])
#         colnames(fq) <- c("rowname", "log2FC")
#         fq$name <- y
#       } else {
#         fq <- data.frame(
#           rowname = levels(seu.obj.sub@meta.data[[groupBy]]),
#           log2FC = rep(NA, length(levels(seu.obj.sub@meta.data[[groupBy]]))),
#           name = rep(y, length(levels(seu.obj.sub@meta.data[[groupBy]])))
#         )
#       }
#       return(fq)
#     })
#     lfc.df <- do.call(rbind, res.list)
#     lfc.df$name <- as.factor(lfc.df$name)
#     res.df <- lfc.df %>% 
#       pivot_wider(names_from = name, values_from = log2FC) %>% 
#       left_join(res.df, by = "rowname") %>% 
#       as.data.frame()
    return(res.df)
  })
  res <- do.call(rbind, res.list)

  if(res_only){
    return(res)
  }
  else{
    res$contrast <- factor(
      res$contrast, levels = unname(sapply(looper, function(x) {paste(rev(x), collapse = "_VS_")}))
    )

    #this is hardcoded... fix
    res_dots <- as.data.frame(prop.table(cellCnts, 2) * 100)
    res_dots$cellSource <- sampleData[match(res_dots$Var2, rownames(sampleData)), "cellSource"]
      res_dots$cellSource <- factor(res_dots$cellSource, levels = c("Acclimated", "Stressed", "BRD"))
#       res_dots <- mutate(
#         cellSource = factor(cellSource, levels = c("Acclimated", "Stressed", "BRD"))
#       )
    sig.flags <- res[res$PValue < pVal_cutoff & abs(res$logFC) > lfc_cutoff, ]
    sig.flags <- sig.flags[sig.flags$FDR < FDR_cutoff, ]
    sig.flags <- sig.flags[! is.na(sig.flags$contrast), ] %>%
      mutate(
        p.signif = symnum(FDR, cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 0.1, Inf),
                          symbols = c("****", "***", "**", "*", "\u2020", "ns"))
      )
    print(res)
    print(sig.flags)
#     sig.list <- lapply(1:nrow(sig.flags), function(z){
# #       if (comp == "cellSource") {
# #         tp1 <- paste0(strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]][1])
# #         xmax <- match(tp1, levels(res_dots$cellSource))
# #         tp2 <- paste0(strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]][3])
# #         xmin <- match(tp2, levels(rev(res_dots$cellSource)))
# #         tp <- paste0(strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]][2])
# #         xmin <- match(tp2, levels(rev(res_dots$cellSource)))
# #       } else {
# #         tp1 <- strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]][1]
# #         xmax <- match(tp1, levels(sampleData$cellSource))
# #         tp2 <- strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]][4]
# #         xmin <- match(tp2, levels(sampleData$cellSource))
# #         tp <- "normal"
# #       }
#       sig.list <- lapply(1:nrow(sig.flags), function(z){
#     # Extract groups from the contrast column
#     contrast_split <- strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]]
#     if (length(contrast_split) < 3) {
#         stop("Error: contrast string does not contain enough components.")
#     }
    
#     tp1 <- contrast_split[1]  # First group in the comparison
#     tp2 <- contrast_split[3]  # Second group in the comparison
    
#     xmax <- match(tp1, levels(res_dots$cellSource))
#     xmin <- match(tp2, levels(res_dots$cellSource))
#     tp <- "Comparison"
          
#       cluster <- sig.flags[z ,]$rowname
#       p.signif <- sig.flags[z ,]$p.signif
#       max_val <- max(na.omit(filter(res_dots, Var1 == cluster))$Freq)
#       total_max <- max(na.omit(res_dots$Freq))
#       value <- max_val + total_max * 0.075
      
#       df <- data.frame(
#         Var1 = factor(cluster, levels = rownames(cellCnts)),
#         x = comp,
#         .y. = "Freq",
#         group1 = tp1,
#         group2 = tp2,
#         p.signif = as.character(p.signif),
#         max_val = max_val,
#         total_max = total_max,
#         y.position = value,
#         xmin = xmin,
#         xmax = xmax
#       )
#       df[[comp]] <- tp
#       return(df)
#     })
 sig.list <- lapply(1:nrow(sig.flags), function(z){
    # Extract groups from the contrast column
    contrast_split <- strsplit(as.character(sig.flags[z ,]$contrast), "_")[[1]]
    if (length(contrast_split) < 3) {
        stop("Error: contrast string does not contain enough components.")
    }
    
    tp1 <- contrast_split[1]  # First group in the comparison
    tp2 <- contrast_split[3]  # Second group in the comparison
    
    xmax <- match(tp1, levels(res_dots$cellSource))
    xmin <- match(tp2, levels(res_dots$cellSource))
    tp <- "Comparison"

    cluster <- sig.flags[z ,]$rowname
    p.signif <- sig.flags[z ,]$p.signif
    max_val <- max(na.omit(filter(res_dots, Var1 == cluster)$Freq))
    total_max <- max(na.omit(res_dots$Freq))
    value <- max_val + total_max * 0.075
    
    df <- data.frame(
        Var1 = factor(cluster, levels = rownames(cellCnts)),
        x = comp,.y. = "Freq",
        group1 = tp1,
        group2 = tp2,
        p.signif = as.character(p.signif),
        max_val = max_val,
        total_max = total_max,
        y.position = value,
        xmin = xmin,
        xmax = xmax
    )
    df[[comp]] <- tp
    return(df)
})     
      
    sig.df <- do.call(rbind, sig.list)
    sig.df <- sig.df %>% 
      group_by(Var1) %>% 
      mutate(
        n_row = row_number(),
        y.position = max_val + total_max * 0.075 * n_row
      ) %>% as.data.frame()

#     browser()
    p <- ggplot(res_dots, aes_string(x = "cellSource", y = "Freq", color = comp, fill = comp)) + 
      geom_boxplot(alpha = 0.25, outlier.color = NA) + 
      geom_point(
        size = 2, position = position_jitter(width = 0.25)
      ) + 
      stat_pvalue_manual(data = sig.df) + 
      labs(x = NULL, y = "Proportion (%)", color = "cellSource", fill = "cellSource") + 
      theme_bw() + 
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "black", size = 0.1, linetype = "solid"), 
        strip.background = element_rect(fill = NA, color = NA), 
        strip.text = element_text(size = 14), 
        axis.ticks.x = element_blank(), 
        axis.title = element_text(color = "black", size = 12),
        axis.text = element_text(color = "black", size = 11),
        axis.text.x = element_blank()
      ) #+
#       facet_wrap(Var1 ~ ., scales = "fixed", nrow = 2) + 
#       facet_wrap(Var1 ~ ., scales = "fixed", nrow = 1) + 
#       scale_fill_manual(
#         values = c("#FFEEFF", "#FFC8DD", "#FF91AE", "#CDB4DB"),
#         labels = c("d0" = "0", "d28" = "4", "d56" = "8", "d126" = "18")
#       ) +
#       scale_colour_manual(
#         values = c("#FFEEFF", "#FFC8DD", "#FF91AE", "#CDB4DB"),
#         labels = c("d0" = "0", "d28" = "4", "d56" = "8", "d126" = "18")
#       )
    return(p)
  }

}