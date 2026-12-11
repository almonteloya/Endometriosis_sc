## Markers for broad celltypes

library(ggplot2)
library(spatstat.core)
library(Seurat)
library(dittoSeq)
library(dplyr)
 
dir_in='/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/'
dir_out<- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/reviews/markers/'

dir.create(dir_out)
s_obj = readRDS(file=paste0(dir_in,"merged_data_celltype_all_2025.RDS"))
s_obj_meta = readRDS(file=paste0(dir_in,"metadata_merged_all_2026.RDS"))
stopifnot(colnames(s_obj)==rownames(s_obj_meta))
s_obj@meta.data=s_obj_meta



## Markers based on literature, see methods 

Stromal <- c("MME")
Fibroblast <- c("DCN", "PDGFRA", "COL1A1")
Endothelia <- c("PECAM1","ENG")
LE=c( "PDPN", "PROX1", "FLT4")
Peri <- c("TAGLN", "ACTA2", "MYH11")
Immune <- c("CD14","PTPRC")
Epithelial <- c("EPCAM","KRT19", "KRT18")
Ciliated <-  c("SNTN", "FOXJ1", "TP73", "PIFO")

All_markers<-c(Stromal,Fibroblast,Peri,Epithelial,Ciliated,Endothelia,LE,Immune)

levels(s_obj$broad_label1)
s_obj$label_order <- factor(s_obj$broad_label1, levels = c(
  "Immune",
  "Lymphatic Endothelia",
  "Vascular Endothelia",
  "Ciliated Epithelia",     
  "Unciliated_Epithelia",
  "Perivascular",
  "Stromal_fibroblast"
))
Idents(s_obj) <- s_obj$label_order

table(is.na(Idents(s_obj)))
pdf(paste0(dir_out,"Markers_broad2.pdf"),height = 4,width=9)
DotPlot( s_obj, features=All_markers,cols = c("yellow", "red")) + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 14),  # Increase font size for x-axis text
    axis.text.y = element_text(size = 16),  # Increase font size for y-axis text
    axis.title = element_text(size = 16),   # Increase font size for axis titles
    plot.title = element_text(size = 16)    # Increase font size for plot title
  )
dev.off()


pdf(paste0(dir_out,"Markers_broad3.pdf"),height = 4,width=9)
DotPlot( s_obj, features=All_markers,  scale = TRUE) + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 14),  # Increase font size for x-axis text
    axis.text.y = element_text(size = 16),  # Increase font size for y-axis text
    axis.title = element_text(size = 16),   # Increase font size for axis titles
    plot.title = element_text(size = 16)    # Increase font size for plot title
  ) +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish   
  )
dev.off()


p <- DotPlot( s_obj, features=All_markers,  scale = TRUE) + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 14),  # Increase font size for x-axis text
    axis.text.y = element_text(size = 16),  # Increase font size for y-axis text
    axis.title = element_text(size = 16),   # Increase font size for axis titles
    plot.title = element_text(size = 16)    # Increase font size for plot title
  ) +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish   )

dotplot_data <- p$data

source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"
write.csv(dotplot_data, 
          file = paste0(source_data_out, "Fig2B.csv"),
          row.names = FALSE,quote = F)
