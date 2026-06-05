####--- Marker mesenchymal cells


.libPaths("~/R/x86_64-pc-linux-gnu-library/4.1")
library(ggplot2)
library(spatstat.core)
library(Seurat)
library(dittoSeq)


dir_in="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/"
dir_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/reviews/markers/"

## Markers according to Linda's team
Fibroblast_general <- c("MME", "DCN", "PDGFRA", "IGF1")

## State
PE=c("TUNAR", "F13A1", "TGFB1", "FOXL2","SFRP1")

ESE=c( "PLCL1", "PCSK6", "TPPP3", "CILP","CALB2")
MSE=c("CFD", "APOD", "TGM2", "DKK1", "S100A4", "TIMP3")
LSE=c("LEFTY2", "TRIB1", "CXCL8", "SMAD7")
SR=c("PGR", "ESR1")

##---- Specific markers
mmp=c("MMP10", "MMP3","MMP1")
MMP_other=c("IGFBP1", "LEFTY2")
Cycling=c("MKI67", "TYMS", "CDK1", "TOP2A")
HSP=c("CRYAB","HSPA6","HSPA1A")
periv=c("MCAM","RGS5","ACTA2")




All_markers=c(Fibroblast_general,
              PE,Cycling,mmp,MMP_other,
              ESE,MSE,LSE,HSP,periv,SR)
              

##Stromal
celltype="Stromal"
stro_obj=readRDS(paste0(dir_in, celltype,"_obj_2026.RDS"))
stro_meta=readRDS(paste0(dir_in,"metadata/stromal_meta_2026.RDS"))

stro_obj@meta.data = stro_meta
Idents(stro_obj)<-stro_obj$celltype_new

levels(Idents(stro_obj))
new_levels=c("Endometrial stromal-3", "Endometrial stromal Cycling",
             "Endometrial stromal MMPs",
"Endometrial stromal-2","Endometrial stromal-1","Endometrial stromal HSPs","Pericyte")

ct=factor(as.character(Idents(stro_obj)),levels=new_levels)
stro_obj$celltype=ct
Idents(stro_obj)<-stro_obj$celltype

pdf(paste0(dir_out,"stromal_markers_jan2026.pdf"),height =4, width=15)
print(
  DotPlot(stro_obj, features = unique(All_markers), dot.scale = 6, scale=T,cols = c("yellow", "red")) +
    theme(axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5, hjust = 1)) +
    labs(x = NULL)
)
dev.off()

All_markers=c(PE,Cycling,mmp,MMP_other,
              ESE,MSE,LSE,HSP,periv,SR)

pdf(paste0(dir_out,"stromal_markers_jan2026_color.pdf"),height =4, width=15)
print(
  DotPlot(stro_obj, features = unique(All_markers), dot.scale = 6, scale=T,cols = c("yellow", "red")) +
    theme(axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5, hjust = 1)) +
    labs(x = NULL) + 
    scale_color_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-2, 2),
      oob = scales::squish   # prevents gray for out-of-range values
    ) 
)
dev.off()


stromal=c("MME","DCN","PDGFRA","COL1A1","IGF1")

pdf(paste0(dir_out,"stromal_markers_jan2026_color.pdf"),height =4, width=15)


DotPlot(stro_obj, features = unique(stromal), dot.scale = 6, scale = FALSE) +
  scale_color_gradient(low = "grey80", high = "red") +
  theme(axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = NULL)



tbl <- table(stro_meta$annotation_updated,stro_meta$Phase_menstrual_reduced)
(prop.table(tbl, margin = 1) * 100)



