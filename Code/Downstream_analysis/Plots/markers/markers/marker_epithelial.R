#### Mapping markers from atlas to own dataset

dir_out="~/markers/"

## Epihtelial
dir_in <- '~/seurat_objects/'
S_object <- readRDS(sprintf("%s/Epithelial_obj_2025.RDS",dir_in))
S_object_meta <- readRDS(sprintf("%s/metadata/epithelial_meta.RDS",dir_in))


S_object@meta.data=S_object_meta
Idents(S_object)=(S_object$celltype_new)


### Atlas



### Selected markers

general=c("PAX8","EPCAM")
glandular=c("PAEP","GPX3","SCGB1D2")
gland_PE=c("TRH", "KMO","IHH")
se=c("MMP7","PLCG2")
ese=c( "HPRT1",
         "SUFU", "OPRK1", "CBR3")
mse= c("S100P" ,"SCGB2A2","ABCG1")
emt=c( "ZEB1","ZEB2","TWIST1", "TWIST2")
hsp=c("DNAJC10","HSPE1")
lum=c("LGR5","VTCN1","CLDN22","SULT1E1","LEFTY1","PTGS1","IL6","TNF","WNT7A")
ciliated=c("PIFO", "FOXJ1", "TP73")
muc=c("BPIFB1", "TFF3", "MUC5B","SAA1")
SR=c("PGR", "ESR1")

markers=c(general,
          gland_PE,glandular,
          ese, mse,
          emt, hsp,
          lum,
          ciliated,
          muc,SR)

new_levels=c("Glandular HSPs","Glandular EMT", "Glandular-1",
"Glandular-2","Glandular-3", 
"Luminal","Ciliated","MUC5B+")                  


Idents(S_object)=factor(S_object$celltype_new,levels=new_levels)


library(dittoSeq)
dittoDimPlot(S_object,var ="celltype_new" )


#pdf(paste0(dir_out,"epithelial_markers_jan2026.pdf"),height =4, width=12)
DotPlot(S_object,features=unique(markers),dot.scale=6,
        cols=c("grey", "red"),col.min=0,col.max = 1,scale = T)+
  theme(axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5, hjust=1))  + 
  ggtitle("Epithelial markers")+
  labs(x = NULL)
#dev.off()



DotPlot(S_object,features=unique(markers),dot.scale=6,
        cols=c("grey", "red"),scale = F)+
  theme(axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5, hjust=1))  + 
  ggtitle("Epithelial markers")+
  labs(x = NULL)

markers=c(gland_PE,glandular,
          ese, mse,
          emt, hsp,
          lum,
          ciliated,
          muc,SR)
pdf(paste0(dir_out,"epithelial_markers_jan2026_color.pdf"),height =4, width=12)

DotPlot(
  S_object,
  features = unique(markers),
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

  
  
    labs(x = NULL)
dev.off()
tbl <- table(S_object$celltype_new,S_object$Phase_menstrual_reduced)
(prop.table(tbl, margin = 1) * 100)


library(dittoSeq)
dittoPlot(S_object, var="EPCAM", group.by = "celltype_new",
          plots = c("vlnplot"))

