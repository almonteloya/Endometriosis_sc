.libPaths("~/R/x86_64-pc-linux-gnu-library/4.1/")
.libPaths()

#### Re anotation
library(ggplot2)
library(spatstat.core)
library(Seurat)
library(dittoSeq)

dir_in <- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/'

## Stromal
s_obj <- readRDS(sprintf("%s/Stromal_obj_2025.RDS",dir_in))
Idents(s_obj)<-s_obj$seurat_clusters
s_obj = subset(s_obj, idents = c(0,1,2,3,4,5,6))

new_names=c("Endometrial stromal-1","Endometrial stromal-2",
            "Endometrial stromal HSPs","Endometrial stromal-3",
            "Endometrial stromal MMPs","Endometrial stromal Cycling","Pericyte")

levels(Idents(s_obj))=new_names
s_obj$celltype_new=Idents(s_obj)
dittoDimPlot(s_obj,"celltype_new")

saveRDS(s_obj@meta.data,paste0(dir_in,"metadata/stromal_meta_2026.RDS"))
saveRDS(s_obj,paste0(dir_in,"Stromal_obj_2026.RDS"))

### Epithelial
s_obj <- readRDS(sprintf("%s/Epithelial_obj_2025.RDS",dir_in))
Idents(s_obj)<-s_obj$annotation

new_names=c(
  "Glandular-1",
  "Glandular EMT",
  "Luminal",
  "Glandular HSPs",
  "Ciliated",
  "Glandular-2",
  "Glandular-3",
  "MUC5B+"
)


levels(Idents(s_obj))=new_names
s_obj$celltype_new=Idents(s_obj)
dittoDimPlot(s_obj,"celltype_new")

saveRDS(s_obj@meta.data,paste0(dir_in,"metadata/epithelial_meta.RDS"))


## All metadata
s_obj <- readRDS(sprintf("%s/merged_data_celltype_all_2025.RDS",dir_in))
s_obj_meta <- readRDS(sprintf("%s/metadata_merged_all.RDS",dir_in))
s_obj@meta.data=s_obj_meta

Idents(s_obj)=s_obj$author_celltype

new_level=c("T_reg","Plasma_cells",
 "NK_cells","MAST","Lymphatic",
 "Innate_lymphoid","cDC1","CD8+_T_cells",
 "Monocytes","Stressed_T_cells","Macrophages",
 "Stromal_fibroblast","Unciliated_Epithelia", "Endothelia",
 "Perivascular","Ciliated_Epithelia")

levels(s_obj$author_celltype)=new_level 
s_obj$celltype_new=Idents(s_obj)
dittoDimPlot(s_obj,"celltype_new")

### Broad
Idents(s_obj)=s_obj$labels_singleR_reduced

new_level=c("Immune","Stromal_Fibroblast","Unciliated_Epithelia",
            "Endothelia","Perivascular","Ciliated_Epithelia" )

levels(s_obj$labels_singleR_reduced)=new_level 
s_obj$celltype_new_broad=Idents(s_obj)
dittoDimPlot(s_obj,"celltype_new_broad")

saveRDS(s_obj@meta.data,paste0(dir_in,"metadata/metadata_merged_all_2.RDS"))

### Cellchat data
s_obj <- readRDS("/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/merged_data_cellchat.RDS")
CT=as.factor(s_obj$immune_alltype_3)

new_level=c(
  "CD8+ T cells",
  "cDC1",
  "Ciliated",
  "Endothelia",
  "Innate lymphoid",
  "Lymphatic",
  "Macrophages",
  "MAST",
  "Monocytes",
  "NK cells",
  "Plasma cells",
  "Perivascular",
  "Stressed_T_cells",
  "Stromal_fibroblast",
  "T reg",
  "Unciliated_Epithelia"
)

levels(CT)=new_level 
s_obj$celltype_new=CT
saveRDS(s_obj@meta.data,paste0(dir_in,"metadata/metadata_merged_cellchat.RDS"))

