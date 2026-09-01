# Endothelia as broad
library(spatstat.core)
library(Seurat)
library(dplyr)

s_obj=readRDS("~/seurat_objects/merged_data_celltype_all_2025.RDS")
s_obj_meta= readRDS(("~/seurat_objects/metadata_merged_all.RDS"))
stopifnot(colnames(s_obj)==rownames(s_obj_meta))

s_obj@meta.data = s_obj_meta
unique(s_obj$all_celltype)
Idents(s_obj)=(s_obj$all_celltype)

LC=names(Idents(s_obj)[Idents(s_obj)=="Lymphatic"])
dittoDimPlot(object = s_obj,cells.use =LC )
s_obj$LC_highlight <- ifelse(
  s_obj$all_celltype == "Lymphatic",
  "Lymphatic",
  "Other"
)

dittoDimPlot(
  s_obj,
  var = "LC_highlight",
  color.panel = c("red","grey85")
)



### Now we add it to the object 

s_obj$labels_singleR_reduced <- as.character(s_obj$labels_singleR_reduced)

s_obj$labels_singleR_reduced[LC] <- "Lymphatic Endothelia"
s_obj$labels_singleR_reduced <- factor(s_obj$labels_singleR_reduced)
Idents(s_obj) <- "labels_singleR_reduced"
dittoDimPlot(
  s_obj,
  var = "labels_singleR_reduced",
)

## And we change the endothelia
levels(s_obj$labels_singleR_reduced)=c("Ciliated Epithelia","Vascular Endothelia",
"Immune","Lymphatic Endothelia","Perivascular","Stromal_fibroblast","Unciliated_Epithelia")
dittoDimPlot(
  s_obj,
  var = "labels_singleR_reduced",
)

s_obj$broad_label1=s_obj$labels_singleR_reduced


levels(s_obj$labels_singleR_reduced)=c("Ciliated Epithelia","Endothelia",
                                       "Immune","Endothelia","Perivascular","Stromal_fibroblast","Unciliated_Epithelia")
dittoDimPlot(
  s_obj,
  var = "labels_singleR_reduced",
)

s_obj$broad_label2=s_obj$labels_singleR_reduced


saveRDS(s_obj@meta.data,
        "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/metadata_merged_all_2026.RDS")




