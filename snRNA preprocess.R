
library(scDblFinder)
library(BUSpaRse)
library(DropletUtils)
library(Seurat)
library(SeuratWrappers)
library(SoupX)
library(harmony)




dest <- "file_with_alignments/"

samples <- paste0(list.files(dest))

batch_metadata <- data.frame(batch = c("lab1", "lab2"), sample = samples)


seurats <- list()


for (i in seq_along(samples)) {
  
  
  #### for kallisto bustools processed samples - replace if using cellranger or other
  splice_raw <- read_count_output(paste0(dest, samples[i], "/"), name = "genes", tcc = FALSE)
  tot_counts <- Matrix::colSums(splice_raw)
  bc_rank <- barcodeRanks(splice_raw, lower = 1)
  splice_mat <- splice_raw[, tot_counts > metadata(bc_rank)$inflection]
  keepgenes <- grep("mito|chloro", rownames(splice_mat), invert = TRUE, value = TRUE)
  splice_mat <- splice_mat[rownames(splice_mat) %in% keepgenes, ]
  ####
  
  obj <- CreateSeuratObject(counts = splice_mat, min.cells = 3, min.features = 3)
  obj <- NormalizeData(obj, assay = "RNA")

  obj <- subset(obj, subset = nCount_RNA >= quantile(nCount_RNA, 0.9) & nFeature_RNA >= quantile(nFeature_RNA, 0.90)) #change based on results
  obj <- subset(obj, subset = nCount_RNA <= quantile(nCount_RNA, 0.99))
  
  # Doublet removal
  
  sce <- scDblFinder(as.SingleCellExperiment(obj))
  obj <- as.Seurat(sce)
  obj <- subset(obj, subset = scDblFinder.class == "singlet")
  
  # SoupX
  
  soup_channel <- SoupChannel(tod = splice_raw[rownames(obj),], toc = LayerData(obj, assay = "RNA", layer = "counts"))
  obj <- SCTransform(obj, assay = "RNA")
  obj <- RunPCA(obj)
  obj <- RunUMAP(obj, dims = 1:30, reduction = "pca")
  obj <- FindNeighbors(obj, reduction = "umap", dims = 1:2)
  obj <- FindClusters(obj, resolution = 0.1, algorithm = 3, method = "igraph")
  soup_channel <- setClusters(soup_channel, obj$seurat_clusters)
  soup_channel <- autoEstCont(soup_channel, tfidfMin = 0.5, forceAccept = TRUE)
  cleaned_counts <- adjustCounts(soup_channel, roundToInt = TRUE)
  obj <- CreateSeuratObject(counts = cleaned_counts)
  
  obj$sample <- samples[i] # add per whatever you want
  obj$batch <- batch_metadata[match(batch_metadata$sample, obj$sample), "batch"]
  
  
  
  obj <- SCTransform(obj, assay = "RNA")
  obj <- NormalizeData(obj, assay = "RNA")
  
  seurats[[i]] <- obj
  
  print(paste0(samples[i], " completed"))
}

umi_list <- list()
genes_list <- list()
for (i in seq_along(samples)) {
  umi_list[[i]] <- summary(seurats[[i]]$nCount_RNA)[c(1,3,4,6)]
  genes_list[[i]] <- summary(seurats[[i]]$nFeature_RNA)[c(1,3,4,6)]
  
}

names(umi_list) <- samples
names(genes_list) <- samples

do.call("rbind", umi_list)
do.call("rbind", genes_list)



integ_features <- SelectIntegrationFeatures(object.list = seurats, nfeatures = 2000)

merged_seurat <- merge(seurats[[1]], y = seurats[-1], add.cell.id = c(1:length(seurats)), merge.data = T)

VariableFeatures(merged_seurat) <- integ_features


merged_seurat <- ScaleData(merged_seurat, assay = "SCT")

DefaultAssay(merged_seurat) <- "SCT"

merged_seurat <- RunPCA(merged_seurat, assay = "SCT", verbose = FALSE)

merged_seurat <- IntegrateLayers(object = merged_seurat, method = HarmonyIntegration, group.by.vars = c('batch', 'sample'), assay = "SCT")


merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:30, reduction.name = "umap", seed.use = 1337, min.dist = 0.3, spread = 1.5, n.neighbors = 20) #UMAP from "integration"

#merged_seurat <- RunUMAP(merged_seurat, reduction = "pca", dims = 1:30, reduction.name = "umap", seed.use = 1337, min.dist = 0.3, spread = 1.5, n.neighbors = 20) #UMAP from "merged"

merged_seurat <- FindNeighbors(merged_seurat, reduction = "umap", dims = 1:2, assay = "SCT")

merged_seurat <- FindClusters(merged_seurat, resolution = 0.08, algorithm = 3) # resolution for more or less clusters


DimPlot(merged_seurat, 
        reduction = "umap", 
        label = T, 
        label.size = 4, 
        pt.size = 1.1,  
        label.box = T, 
        repel = T,  
        raster = F, group.by = "seurat_clusters")



# root_atlas <- RunTSNE(root_atlas, reduction = "pca", dims = 1:30, seed.use = 1337, check_duplicates = FALSE) # pca or harmony
# 
# DimPlot(root_atlas,
#         reduction = "tsne",
#         label = T,
#         label.size = 4,
#         pt.size = 1.1, label.box = T,
#         repel = T, raster = F, group.by = "sample")



















