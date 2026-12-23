#!/usr/bin/Rscript

#load custom functions & packages
source("/pl/active/dow_lab/dylan/repos/scrna-seq/analysis-code/customFunctions_Seuratv5.R")

######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   begin preprocessing   ######## <<<<<<<<<<<<<<
######################################## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
outName <- "20260722_allCells_testflight"

# ## Define a function to pass to `load10x` that will fix the gene symbols
clean_gene_symbols <- function(indata = NULL, infile = NULL){
#     #Trim "bovine_ref_genome_correct_" prefix
    rownames(indata) <- gsub("bovine_ref_genome_correct_", "", rownames(indata))
     #Trim "ref_+" prefix that accompanies all of the viral sequences
    rownames(indata) <- gsub("ref__+", "", rownames(indata))
    #Add "MT-" prefix to mitochondiral features
    rownames(indata) <- ifelse(rownames(indata) %in% c("ND1", "ND2", "COX1", "COX2", "ATP8", "COX3", "ND3", "ND4L", "ND5", "ND6", "CYTB"), paste0("MT-", rownames(indata)), rownames(indata))
    return(indata)
}


load10x(din = "../input/", dout = "../output/s1/", outName = outName, testQC = F,
        nFeature_RNA_high = 6500, nFeature_RNA_low = 200, 
        nCount_RNA_high = 40000, nCount_RNA_low = 100, 
        percent.mt_high = 12.5, 
        mt_pattern = "^MT-",
        clean_gene_symbols = clean_gene_symbols,
        nfeatures = 2000,
        removeDubs = TRUE, removeRBC_pal = FALSE, 
        pal_feats = NULL, isolatePalRBC = FALSE,
        featPlots = c("PTPRC", "CD3E", "CD8A", "GZMA", 
                      "IL7R", "CD163", "FLT3", "HLA-DRA", 
                      "CD4", "MS4A1", "CSF3R","HBM")
       )

#integrate the data using all of the four Seurat v5 integration methods
seu.obj <- integrateData(din = "../output/s1/", dout = "../output/s2/", outName = outName, normalization.method = "LogNormalize",
                         runAllMethods = TRUE, indReClus = F)

## Complete dimension reduction and clustering of integrated data 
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
            "IL7R", "ANPEP", "FLT3", "HLA-DRA", 
            "CD4", "MS4A1", "CSF3R","HBM"
        )
    )
}
saveRDS(seu.obj, paste0("../output/s3/", outName,"_S3.rds"))

###################################### <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#######   end preprocessing   ######## <<<<<<<<<<<<<<
###################################### <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
