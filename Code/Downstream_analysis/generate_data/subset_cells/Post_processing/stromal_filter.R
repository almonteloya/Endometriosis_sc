### Filter out small subpopulation
.libPaths("~/R/x86_64-pc-linux-gnu-library/4.1/")
.libPaths()

#### Re anotation
library(ggplot2)
library(spatstat.core)
library(Seurat)
library(dittoSeq)

dir_in <- '~/seurat_objects/'

## Stromal
s_obj <- readRDS(sprintf("%s/Stromal_obj_2025.RDS",dir_in))
Idents(s_obj)<-s_obj$seura_clusters


levels(Idents(s_obj))=new_names
s_obj$celltype_new=Idents(s_obj)
dittoDimPlot(s_obj,"celltype_new")


s_obj = subset(s_obj, idents = c(1,2,3,4,5,6))


dittoDimPlot(s_obj,"celltype_new")
saveRDS(s_obj,paste0(dir_in,"Stromal_obj_2026.RDS"))
saveRDS(s_obj@meta.data,paste0(dir_in,"metadata/stromal_meta_2026.RDS"))
