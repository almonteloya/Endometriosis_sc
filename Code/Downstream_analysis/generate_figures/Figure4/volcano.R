## Volcano plots with highlighting genes from GSEA

library(ggplot2)
library(dittoSeq)
library(clusterProfiler)
organism = "org.Hs.eg.db"
library(organism, character.only = TRUE)

volcanoplot<-function(DEG,gene_list){
  DEG$diffexpressed <- "NO"
  ##UP VS DOWN
  DEG$diffexpressed[DEG$avg_log2FC > .25 & DEG$avg_log2FC > 0 & DEG$p_val_adj < 0.05] <- "UP"
  DEG$diffexpressed[DEG$avg_log2FC < -0.25  & DEG$p_val_adj < 0.05] <- "DOWN"
  DEG$delabel <- NA
  ## If its either up or down get the name of the genes
  DEG$delabel[DEG$diffexpressed != "NO"] <- rownames(DEG)[DEG$diffexpressed != "NO"]
  DEG$fontface <- ifelse(DEG$delabel %in% gene_list, "bold", "plain")
  print(ggplot(data=DEG, aes(x=avg_log2FC, y=-log10(p_val), col=diffexpressed, label=delabel))  +
          geom_point(alpha = .5) + theme_minimal()  +  geom_text_repel(aes(fontface = fontface),force=.2,size=6,max.overlaps =20) +
          scale_color_manual(values=c("blue", "gray", "red")) + 
          labs(x = "Downregulated endometriosis     Avg Log2FC       Upregulated endometriosis"))    +
    theme(axis.title.x = element_text(size = 12))
}



###------------------ STROMAL

##---- Secretory
dir_GSEA = "GSEA_output/"
dir_out="Fig3/"
##-- Reading the GSEA
pat<-"*RDS$"
files_GSEA<- list.files( path= dir_GSEA, pattern = pat, full.names = TRUE)
filtered_markers <- lapply(files_GSEA, readRDS)
names(filtered_markers)<-  basename(files_GSEA)


###------------------ Epithelial

##---- Secretory
dir_GSEA = "/epithelial_specific/GSEA/"
dir_out="Fig4/"
##-- Reading the GSEA
pat<-"*RDS$"
files_GSEA<- list.files( path= dir_GSEA, pattern = pat, full.names = TRUE)
filtered_markers <- lapply(files_GSEA, readRDS)
names(filtered_markers)<-  basename(files_GSEA)

####------ EMT
DEG_EMT<-readRDS("EMC-epithelia-1_secretory_DEG.RDS")
gsea<-filtered_markers[[2]]

path1<-gsea[(gsea$Description=="regulation of locomotion"),]$core_enrichment
path2<-gsea[(gsea$Description=="cell migration"),]$core_enrichment
path3<-gsea[(gsea$Description=="cell adhesion"),]$core_enrichment

genes_selected<-c(path1,path2,path3)
split_vector <- strsplit(genes_selected, "/")
gene_list<-unique(unlist(split_vector))
## Printing volcano
pdf(paste0(dir_out,"EMC_volcano.pdf"))
volcanoplot(DEG_EMT,gene_list)
dev.off()

####------ Ciliated
DEG_Cil<-readRDS("/Ciliated-epithelia_secretory_DEG.RDS")
gsea<-filtered_markers[[1]]
genes_selected<-gsea[(gsea$Description=="programmed cell death"),]$core_enrichment
split_vector <- strsplit(genes_selected, "/")
gene_list<-unique(unlist(split_vector))
## Printing volcano
pdf(paste0(dir_out,"Cil_volcano.pdf"))
volcanoplot(DEG_Cil,gene_list)
dev.off()



##---- Proliferative
dir_GSEA = "epithelial_specific/GSEA/"
dir_out="/Fig4/"
##-- Reading the GSEA
pat<-"*RDS$"
files_GSEA<- list.files( path= dir_GSEA, pattern = pat, full.names = TRUE)
filtered_markers <- lapply(files_GSEA, readRDS)
names(filtered_markers)<-  basename(files_GSEA)

####------ G1
DEG_G1<-readRDS("Glandular_proliferative_DEG.RDS")
gsea<-filtered_markers[[3]]

path1<-gsea[(gsea$Description=="female pregnancy"),]$core_enrichment

genes_selected<-c(path1)
split_vector <- strsplit(genes_selected, "/")
gene_list<-unique(unlist(split_vector))
## Printing volcano
pdf(paste0(dir_out,"Glandular1_volcano.pdf"))
volcanoplot(DEG_G1,gene_list)
dev.off()
