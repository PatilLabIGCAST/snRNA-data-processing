

markers <- read.table("path/to/file", sep = ",", col.names = T, row.names = F)

markers <- markers[markers$tissue == "Leaf", ]


for (c in 1:length(unique(markers$celltype))) {
  if (c == 1) {
    genes_to_check <- markers[markers$celltype == unique(markers$celltype)[c], "sorghum"]
    mark_object <- AddModuleScore(callus_seu, features = list(genes_to_check), name = unique(markers$celltype)[c], assay = "RNA", slot = "data")
    print(paste(unique(markers$celltype)[c], "done"))
  } else {
    genes_to_check <- markers[markers$celltype == unique(markers$celltype)[c], "sorghum"]
    mark_object <- AddModuleScore(mark_object, features = list(genes_to_check), name = unique(markers$celltype)[c], assay = "RNA", slot = "data")
    print(paste(unique(markers$celltype)[c], "done"))
    
  }
}



colnames(mark_object@meta.data) <- gsub("1$", "", as.character(colnames(mark_object@meta.data)))


DotPlot(mark_object, features = unique(markers$celltype), assay = "RNA", cols = 'RdBu', dot.scale = 9, group.by = "monocle_clust") + coord_flip() + theme(axis.text.x = element_text( size = 15), axis.title = element_blank()) #+ RotatedAxis()

FeaturePlot_scCustom(mark_object, features = rev(genes_marks), pt.size = 0.9, colors_use = viridis_magma_dark_high, reduction = "monocle", raster = F) + NoLegend() + xlab("umap_1") + ylab("umap_2") + patchwork::plot_layout(guides = "collect")  #+ NoLegend()


for (i in levels(mark_object$seurat_clusters)) {
  
  Dplot <- DotPlot(subset(mark_object, seurat_clusters == i), features = unique(markers$celltype), assay = "RNA", group.by = "seurat_clusters", cols = 'RdBu', dot.scale = 7) + coord_flip() #+ NoLegend()
  
  print(Dplot)
  
}