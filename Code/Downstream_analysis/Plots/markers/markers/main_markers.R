##Marker plots
library(spatstat.core)
library(Seurat)
library(dplyr)
library(ggplot2)
library(dittoSeq)

# Markers
epithelial=c("EPCAM","PAX8","KRT8")
stromal=c("MME","DCN","PDGFRA","COL1A1","IGF1")
immune=c("PTPRC","CD74")

all_mk=c(epithelial,stromal,immune)
dir_out='~/vnlplot/'
dir.create(dir_out)
##---Upload
##Immmune
dir2='~/seurat_objects/'
s_obj_immune = readRDS(file=paste0(dir2,"Immune_obj_2026.RDS"))
s_obj_immune$celltype_new=s_obj_immune$immune_agregate1_c

## Epithelial
celltype="Epithelial"
epi_obj=readRDS(paste0("~/seurat_objects/",
                       celltype,"_obj_2025.RDS"))
epi_obj_meta=readRDS("~/epithelial_meta.RDS")
epi_obj@meta.data=epi_obj_meta


##Stromal
celltype="Stromal"
stro_obj=readRDS(paste0("~/seurat_objects/",
                        celltype,"_obj_2026.RDS"))
st_obj_meta=readRDS("~/stromal_meta_2026.RDS")
stro_obj@meta.data=st_obj_meta

###------ Ploting each one

# Define a common theme for all plots
common_theme <- theme(
  plot.title   = element_blank(),
  axis.text.x  = element_blank(),
  axis.ticks.x = element_blank(),
  axis.title.x = element_blank(),
  legend.text  = element_text(size = 14)
)

## Immune
for (i in seq_along(all_mk)) {
  pdf(paste0(dir_out,all_mk[i],"_Immune.pdf"))
  pl <- dittoPlot(
    s_obj_immune,
    all_mk[i],
    group.by = "celltype_new",
    plots = "vlnplot", vlnplot.scaling="width",
    vlnplot.lineweight = 0.5,
    color.panel = dittoColors()[c(17,16,5,6,9,10,11,12,13,14,15)]
  ) + common_theme
  print(pl)
  dev.off()
}

### Stromal
for (i in seq_along(all_mk)) {
  pdf(paste0(dir_out,all_mk[i],"Stromal_.pdf"))
  pl <- dittoPlot(
    stro_obj,
    all_mk[i],
    group.by = "celltype_new",
    plots = "vlnplot",vlnplot.scaling="width",
    vlnplot.lineweight = 0.5,
    color.panel = dittoColors()[c(5,6,8,9,10,11,12)]
  ) + common_theme
  print(pl)
  dev.off()
}

### Epithelial
for (i in seq_along(all_mk)) {
  pdf(paste0(dir_out,all_mk[i],"_Epithelial.pdf"))
  pl <- dittoPlot(
    epi_obj,
    all_mk[i],
    group.by = "celltype_new",
    plots = "vlnplot",vlnplot.scaling="width",
    vlnplot.lineweight = 0.5,
    color.panel = dittoColors()[c(5,6,8,9,7,11,12,13)]
  ) + common_theme
  print(pl)
  dev.off()
}



pl <- dittoPlot(
  stro_obj,
 "EPCAM",
  group.by = "celltype_new",
  plots = "vlnplot",
  vlnplot.lineweight = 0.5,vlnplot.scaling="width") + common_theme
pl


AverageExpression(
  s_obj_immune,
  group.by = "ident",
  features = "PDGFRA"
)

