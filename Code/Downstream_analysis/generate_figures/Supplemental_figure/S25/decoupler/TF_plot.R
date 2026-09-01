.libPaths("~/R/decoupleR/")
.libPaths()
library("dplyr")
library('spatstat.core')
library("Seurat")

dir_out="~/progenic/"
#### plot differences 
acts = readRDS(paste0(dir_out,"tf_all_cells.RDS"))

sum(acts$p_value<0.05)
obj_s = readRDS("~/merged_data_celltype_all_2025.RDS")

s_progenic =  
  acts %>%
  tidyr::pivot_wider(id_cols = 'source', 
                     names_from = 'condition',
                     values_from = 'score') %>%
  tibble::column_to_rownames(var = 'source') %>%
  Seurat::CreateAssayObject(.)

obj_s[['pathwaysmlm']] = s_progenic

# Change assay
Seurat::DefaultAssay(object = obj_s) <- "pathwaysmlm"

Idents(obj_s)=obj_s$condition_control
obj_s=subset(obj_s,idents = c("disease", "Pristine_control"))

# Scale the data
obj_s <- Seurat::ScaleData(obj_s)
obj_s@assays$pathwaysmlm@data <- obj_s@assays$pathwaysmlm@scale.data




#### Plot most sd
n_tfs <- 20
Idents(obj_s)=obj_s$condition_control
# Extract activities from object as a long dataframe
df <- t(as.matrix(obj_s@assays$pathwaysmlm@data)) %>%
  as.data.frame() %>%
  dplyr::mutate(cluster = Seurat::Idents(obj_s)) %>%
  tidyr::pivot_longer(cols = -cluster, 
                      names_to = "source", 
                      values_to = "score") %>%
  dplyr::group_by(cluster, source) %>%
  dplyr::summarise(mean = mean(score))

# Get top tfs with more variable means across clusters
tfs <- df %>%
  dplyr::group_by(source) %>%
  dplyr::summarise(std = stats::sd(mean)) %>%
  dplyr::arrange(-abs(std)) %>%
  head(n_tfs) %>%
  dplyr::pull(source)

# Subset long data frame to top tfs and transform to wide matrix
top_acts_mat <- df %>%
  dplyr::filter(source %in% tfs) %>%
  tidyr::pivot_wider(id_cols = 'cluster', 
                     names_from = 'source',
                     values_from = 'mean') %>%
  tibble::column_to_rownames('cluster') %>%
  as.matrix()

# Choose color palette
colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
colors.use <- grDevices::colorRampPalette(colors = colors)(100)

my_breaks <- c(seq(min(top_acts_mat), 0, length.out = ceiling(100 / 2) + 1),
               seq(0.05, max(top_acts_mat), length.out = floor(100 / 2)))

# Plot
pdf(paste0(dir_out,"TF_all_Cells.pdf"))
pheatmap::pheatmap(mat = top_acts_mat,
                   color = colors.use,
                   border_color = "white",
                   breaks = my_breaks,
                   cellwidth = 15,
                   cellheight = 15,
                   treeheight_row = 20,
                   treeheight_col = 20) 

dev.off()