#### plot marker

dir_out="~/markers/"

## Epihtelial
dir_in <- '~/seurat_objects/'
S_object <- readRDS(sprintf("%s/Epithelial_obj_2025_2.RDS",dir_in))
Idents(S_object)=(S_object$celltype_new)
unique(Idents(S_object))

### Selected markers

general=c("PAX8","EPCAM")
glandular=c("PAEP","GPX3","MMP7")
glandular2=c("SCGB1D2" , "ACGB1")
gland_PE=c("TRH", "KMO","IHH", "EMID1")
ese=c("SUFU", "OPRK1", "CBR3","HPRT1")
mse= c("CBR3","S100P" ,"SCGB2A2","ABCG1")
emc_high=c( "DCN", "SPARC", "COL3A1", "COL1A1", "LUM")
lum=c("LGR5","IL6","PTGS1","LEFTY1","SULT1E1","CLDN22","VTCN1")
ciliated=c("PIFO", "FOXJ1", "TP73")
muc=c("BPIFB1", "TFF3", "MUC5B","SAA1")
SR=c("PGR", "ESR1")

markers=c(gland_PE,glandular,emc_high,glandular2,
          ese, mse,
          lum,
          ciliated,
          muc,SR)
unique(Idents(S_object))

new_levels=c("Glandular Proliferative","Glandular ECM high", "Glandular",
             "PreGlandular","Glandular Secretory", 
             "Luminal","Ciliated","MUC5B+")                  


Idents(S_object)=factor(S_object$celltype_new,levels=new_levels)


library(dittoSeq)
dittoDimPlot(S_object,var ="celltype_new" )



markers=c(gland_PE,glandular,
          ese, mse,
          emt, hsp,
          lum,
          ciliated,
          muc,SR)
pdf(paste0(dir_out,"epithelial_markers.pdf"),height =4, width=12)

p1=(
  DotPlot(
    S_object,
    features = unique(markers),
    dot.scale = 6,
    scale = TRUE,
    cols = c("yellow", "red")
  ) + theme( axis.text.x = element_text(   size = 15,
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
)
print(p1)
dev.off()
write.csv(p1$data, 
          file = paste0(source_data_out, "Fig4E.csv"),
          row.names = FALSE,quote = F)



