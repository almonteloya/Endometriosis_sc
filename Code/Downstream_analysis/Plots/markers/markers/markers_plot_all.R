##Marker plots
library(spatstat.core)
library(Seurat)
library(dplyr)


# All markers
all_markers <- c(
  "EPCAM", "PAX8", "KRT8", "KRT18", "KRT19", "KRT17", "PAX8P", "SOX9", 
  "LGR5", "MUC5B", "IGF1", "THY1", "PDGFRA","MME" ,
  "DCN", "COL11A2", "PDGFRA", "COL11A1", "COL1A1",
  "PECAM1","ENG", "MCAM","PROX1", "LYVE1", "FLT4", "PDPN", "CLDN5", "CD34", 
  "ESAM","ITGAM", "CD14", "PTPRC","CD74"
)


dir_out='~/markers/'
celltype="Epithelial"
epi_obj=readRDS(paste0("~/seurat_objects/",
                       celltype,"_obj_2025.RDS"))
epi_obj_meta=readRDS("~/epithelial_meta.RDS")
epi_obj@meta.data=epi_obj_meta
Idents(epi_obj)<-epi_obj$celltype_new


##Stromal
celltype="Stromal"
stro_obj=readRDS(paste0("~/seurat_objects/",
                        celltype,"_obj_2026.RDS"))
st_obj_meta=readRDS("~/stromal_meta_2026.RDS")
stro_obj@meta.data=st_obj_meta
Idents(stro_obj)<-stro_obj$celltype_new


### Endothelia
s_obj_all=readRDS("~/merged_data_celltype_all_2025.RDS")
s_obj_all_meta=readRDS("~/metadata_merged_all_2026.RDS")
stopifnot(colnames(s_obj_all)==rownames(s_obj_all_meta))

s_obj_all@meta.data=s_obj_all_meta
Idents(s_obj_all)<-s_obj_all$broad_label2

levels(s_obj_all)
endo=subset(s_obj_all,ident="Endothelia")
rm(s_obj_all)
gc()
Idents(endo)=endo$broad_label1
endo$celltype_new=endo$broad_label1




#### Now immune
dir2='~/seurat_objects/'
s_obj = readRDS(file=paste0(dir2,"Immune_obj_2026.RDS"))
s_obj$celltype_new=s_obj$immune_agregate1_c

### Now merge and plot
merged_object1 <- merge(epi_obj, y = stro_obj)
merged_object2 <- merge(merged_object1, y = endo)
merged_object <- merge(merged_object2, y = s_obj)

rm(merged_object1,merged_object2)
gc()
merged_object <- NormalizeData(merged_object)
Idents(merged_object)<-merged_object$celltype_new



pdf(paste0(dir_out,"all_markers_scaled_all_cells.pdf"),height =7, width=12)

DotPlot(
  merged_object,
  features = unique(all_markers),
  dot.scale = 6,
  scale = TRUE
) +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish   # prevents gray for out-of-range values
  ) +
  theme(
    axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5, hjust = 1)
  ) +
  ggtitle("General markers") +
  labs(x = NULL)

dev.off()
###Averange expression of MME and Fibroblast




