## Markers based on literature

dir_out <- '~/Fig5/'
dir_out2 <- '~/markers/'

dir2='~/seurat_objects/'

s_obj = readRDS(file=paste0(dir2,"Immune_obj_2026.RDS"))

pdf(paste0(dir_out2,"immune_broad_markers.pdf"))
dittoPlot(s_obj,"PTPRC", group.by ="immune_agregate1_c",plots ="vlnplot",
          vlnplot.lineweight = .5,
          color.panel = dittoColors()[c(17,16,5,6,9,10,11,12,13,14,15)])
dittoPlot(s_obj,"CD74", group.by ="immune_agregate1_c",plots ="vlnplot",
          vlnplot.lineweight = .5,
          color.panel = dittoColors()[c(17,16,5,6,9,10,11,12,13,14,15)])

dev.off()
#### markers for this
tcell<-c("CD3D","CD3G","CD3E")
Stresed=c("HSPA6",
          "DNAJB1", "HSPA1A")
cd8_tcell <-c( "CD8A")
T_reg<-c("CD2","CD4","FOXP3")
macrophages<-c("CD68", "MS4A4A", "MS4A7")
monocyte<-c("CD14", "FCGR3A")
cdc1<-c("HLA−DRA", "HLA−DQA1","CLEC9A")
innate_lymphoid<-c("ALDOC","IL4I1")
mast<-c("CD117", "TPSB2", "TPSAB1")
uNK <- c( "KLRC1","NCAM1","CD3D" , "CD3G")
PlasmaB<-c("JCHAIN","IL3RA")
Allimm<-c("PTPRC","CD74")


immune_markers<-c(macrophages,monocyte,tcell,Stresed,cd8_tcell,T_reg,
                  uNK,innate_lymphoid,cdc1,PlasmaB,mast)
Idents(s_obj)<-s_obj$immune_agregate1_c
levels(s_obj)
s_obj$immune_agregate1_c <- gsub("_", " ", s_obj$immune_agregate1_c)
Idents(s_obj) <- s_obj$immune_agregate1_c
#pdf(paste0(dir_out,"immune_markers.pdf"),height =4, width=10)
DotPlot( s_obj, features=unique(immune_markers),cluster.idents=T,cols = c("yellow", "red")) + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
dev.off()

pdf(paste0(dir_out,"immune_markers_color.pdf"),height =4, width=10)
DotPlot( s_obj, features=unique(immune_markers),cluster.idents=T) + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+ 
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish   # prevents gray for out-of-range values
  ) 
dev.off()


DotPlot( s_obj, features=c("PTPRC","CD74"),cluster.idents=T,scale = F) + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+ 
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish   # prevents gray for out-of-range values
  ) 
