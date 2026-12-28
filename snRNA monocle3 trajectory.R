library(monocle3)
library(SeuratWrappers)


cds_obj <- as.cell_data_set(merged_seurat, assay = "RNA")
rowData(cds_obj)$gene_short_name <- row.names(rowData(cds_obj))

cds_obj <- estimate_size_factors(cds_obj)
cds_obj <- preprocess_cds(cds_obj, num_dim = 20)
cds_obj <- align_cds(cds_obj, preprocess_method = "PCA", alignment_group = "sample")
cds_obj <- reduce_dimension(cds_obj, preprocess_method = "Aligned", umap.n_neighbors = 5)



res <- 0.0003 
cds_obj <- cluster_cells(cds_obj, resolution = res)

plot_cells(cds_obj, color_cells_by = "cluster", show_trajectory_graph = F, cell_size = 1.4, group_label_size = 4)

plot_cells(cds_obj, color_cells_by = "seurat_clusters", show_trajectory_graph = F, cell_size = 1.4, group_label_size = 4)

plot_cells(cds_obj, color_cells_by = "sample", show_trajectory_graph = F, cell_size = 1.4, group_label_size = 4)



cds_obj <- learn_graph(cds_obj, use_partition = F, verbose = F, close_loop = T)


plot_cells(cds_obj,
           color_cells_by = "cluster",
           label_groups_by_cluster = F,
           label_leaves = F,
           label_branch_points = F,
           label_roots = F,
           label_cell_groups = T, 
           graph_label_size = 10,
           show_trajectory_graph = T,
           trajectory_graph_segment_size = 1.5,
           cell_size = 1.3, group_label_size = 10) + 
  theme(legend.text = element_text(size = 15), legend.title = element_text(size = 20), legend.key = element_blank()) + 
  guides(colour = guide_legend(title = "Identity", override.aes = list(size = 6)))


cds_obj <- order_cells(cds_obj, reduction_method = 'UMAP', root_cells = colnames(cds_obj[,monocle3::clusters(cds_obj) == 7])) #set root node


plot_cells(cds_obj,
           color_cells_by = "pseudotime",
           label_cell_groups = F,
           group_label_size = 10,
           label_groups_by_cluster=F,
           label_leaves=F,
           label_branch_points=F,
           label_roots = F,
           trajectory_graph_color = "grey40",
           trajectory_graph_segment_size = 2.5,
           cell_size = 1.3,
           graph_label_size = 3, label_principal_points = F)


cds_obj_graph_test_results <- graph_test(cds_obj, neighbor_graph = "principal_graph")

deg_ids <- cds_obj_graph_test_results %>% arrange(q_value) %>% filter(q_value < 0.05)

gene_module_df <- find_gene_modules(cds_obj[deg_ids$gene_short_name,], resolution = res)


plot_cells(cds_obj, cell_size = 1,
           genes=gene_module_df %>% filter(module %in% c(1:max(as.numeric(gene_module_df$module)))),
           show_trajectory_graph = FALSE,
           label_cell_groups = FALSE,
           label_leaves = FALSE) +
  scale_color_gradient2(low = "#FCFDBFFF", mid = "#B63679FF", high = "#000004FF", midpoint = 50)





























