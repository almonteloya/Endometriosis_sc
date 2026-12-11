####--- Marker mesenchymal cells


library(ggplot2)
library(Seurat)
library(dittoSeq)


dir_in="~/seurat_objects/"
dir_out="~/markers/"

## Markers according to Linda's team
Fibroblast_general <- c("MME", "DCN", "PDGFRA", "IGF1")

## State
PE=c("TUNAR", "F13A1", "FOXL2","SFRP1")
ESE=c( "PLCL1", "PCSK6", "TPPP3", "CILP","CALB2")
MSE=c("CFD", "APOD", "TGM2", "DKK1", "S100A4", "TIMP3")
LSE=c("LEFTY2", "TRIB1", "CXCL8", "SMAD7")
SR=c("PGR", "ESR1")

##---- Specific markers
mmp=c("MMP10", "MMP3","MMP1")
MMP_other=c("IGFBP1", "LEFTY2")
Cycling=c("TOP2A","MKI67", "TYMS", "CDK1")
HSP=c("CRYAB","HSPA6","HSPA1A")
periv=c("MCAM","RGS5","ACTA2")




All_markers=c(
  PE,Cycling,mmp,MMP_other,
  ESE,MSE,LSE,HSP,periv,SR)


##Stromal
stro_obj=readRDS(paste0(dir_in, "Stromal_obj_2026.RDS"))
stro_obj@meta.data = stro_meta
Idents(stro_obj)<-stro_obj$celltype_new

levels(Idents(stro_obj))
new_levels=c("eStromal", "eStromal cycling",
             "eStromal MMPs",
             "dStromal early","dStromal mid","dStromal late","Pericyte")

ct=factor(as.character(Idents(stro_obj)),levels=new_levels)
stro_obj$celltype=ct
Idents(stro_obj)<-stro_obj$celltype


All_markers=c(PE,Cycling,mmp,MMP_other,
              ESE,MSE,LSE,HSP,periv,SR)

pdf(paste0(dir_out,"mesynchemal.pdf"),height =4, width=15)
pl=DotPlot(
  stro_obj,
  features = unique(All_markers),
  dot.scale = 6,
  scale = TRUE,
  cols = c("yellow", "red")
) +
  theme(
    axis.text.x = element_text(
      size = 15,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    ),
    axis.text.y = element_text(size = 20)
  ) +
  labs(x = NULL) +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish
  )
print(pl)
dev.off()

source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"
write.csv(pl$data, 
          file = paste0(source_data_out, "Fig3E.csv"),
          row.names = FALSE,quote = F)