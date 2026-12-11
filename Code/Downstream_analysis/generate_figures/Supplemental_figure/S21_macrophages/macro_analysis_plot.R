### Differential expression and gene plotting 
library(ggrepel)
library(ggplot2)
library(spatstat.core)
library(Seurat)

dir_in <- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/immune_specific/macrophages/'
dir_out <- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/reviews/macrophages/'
dir.create(dir_out)


filter_c <- readRDS(file = paste0(dir_in,"myeloid_res03_0317.rds"))

pdf(paste0(dir_out,"UMAP.pdf"))
pl=(dittoDimPlot(filter_c, "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10,11)]))
dev.off()

source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/Supplemental/"
# Extract data from the first ggplot layer
df <- ggplot2::get_layer_data(pl, 1)

# Inspect coordinates and cluster assignments
head(df)

# Check available columns
colnames(df)
write.csv(df,
          file = paste0(source_data_out, "SFig21A.csv"),
          row.names = FALSE,quote = F)

pdf(paste0(dir_out,"UMAP2.pdf"))
dittoDimPlot(filter_c, "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10,11)],legend.show = F) 
dev.off()

Idents(S_object)=S_object$seurat_clusters

markers <- FindAllMarkers(S_object, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
markers %>%
  group_by(cluster) %>%
  top_n(n = 50, wt = avg_log2FC)  %>% as.data.frame()-> top50
write.csv(top50,file=paste0(dir_out,"res03_0317.csv"),quote = F )

### Dotplot

folr2=c("FOLR2", "C1QA", "C1QB","LYVE1","TIMD4")
classical_mono=c( "S100A8", "TREM1", "VCAN")
cd2=c("CD1C", "CLEC10A", "HLA-DQB1")
prolif=c(  "TOP2A", "MKI67", "CDK1")
non_classical=c("FCGR3A", "LILRB2", "SMIM25")
SSp1=c(  "MARCO", "CXCL5", "SPP1")
CXCL3_macro=c("CXCL1" ,"CXCL3" ,"CCL3",  "IL1A")

genes <- c( folr2, cd2,classical_mono, prolif,CXCL3_macro,non_classical,SSp1)
Idents(S_object)=S_object$seurat_clusters

pdf(paste0(dir_out,"dotplot.pdf"),height = 4, width =8)
pl2=(DotPlot(S_object, features = unique(genes), dot.scale = 6) +
        scale_color_gradient2(low = "blue", mid = "white", high = "red") +
        guides(color = guide_colorbar(title = "Relative Expression")) +
        theme(axis.text.x = element_text(size = 8, angle = 90, vjust =.5, hjust = 0.3))  +
        theme(
          legend.title = element_text(size = 12),
          legend.text  = element_text(size = 12),
        ))
dev.off()


write.csv(pl2$data,
          file = paste0(source_data_out, "SFig21B.csv"),
          row.names = FALSE,quote = F)

### Now only control and disease

Idents(S_object)=S_object$condition_full_reduced


pdf(paste0(dir_out,"violin_genes.pdf"))
print(dittoSeq::dittoPlot(S_object, var = "HLA-DRB5", plots = "vlnplot",vlnplot.scaling="width",
                          group.by = "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10)]))


print(dittoSeq::dittoPlot(S_object, var = "HLA-DQA2", plots = "vlnplot",vlnplot.scaling="width",
                          group.by = "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10)]))


print(dittoSeq::dittoPlot(S_object, var = "HSPA1A", plots = "vlnplot",
                          group.by = "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10)]))

print(dittoSeq::dittoPlot(S_object, var = "HSPA6", plots = "vlnplot",vlnplot.scaling="width",
                          group.by = "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10)]))

dev.off()

Idents(S_object)=S_object$condition_full_reduced
diet_sub_2=subset(S_object,idents=c("Disease","Pristine_control"))



###---- Which one can we use DEG


diet_sub_2@meta.data %>%
  filter(Phase_menstrual_reduced == "secretory") %>%
  group_by(seurat_clusters, condition_full_reduced) %>%
  summarise(n_patients = n_distinct(Patient_id), .groups = "drop") %>%
  arrange(seurat_clusters, condition_full_reduced)


####----- DEG

DEG_calculate=function(S_object_sub,celltype){
  
  Idents(S_object_sub) <-S_object_sub[["seurat_clusters"]]
  S_object_sub=subset(S_object_sub,idents=celltype)
  print(paste("Processing",celltype))
  
  Idents(S_object_sub)<-S_object_sub[['Phase_menstrual_reduced']]
  mphase=unique(Idents(S_object_sub))
  print(paste("Processing",mphase))
  Idents(S_object_sub)<-S_object_sub[['condition_full_reduced']]
  print(levels( Idents(S_object_sub)))
  ## this time woth the standard threshold
  DEG<-FindMarkers(S_object_sub ,
                   test.use="MAST",
                   logfc.threshold = .25,
                   latent.vars= c("LIBRARY","Patient_id"),
                   ident.1 = "Disease", ident.2 = "Pristine_control")
  saveRDS(DEG,paste0(dir_out,celltype,"_",mphase,"_DEG.RDS"))
  
}

Idents(diet_sub_2)=diet_sub_2$Phase_menstrual_reduced
pr=subset(diet_sub_2,idents=c("secretory"))

celltypes <- unique(pr$seurat_clusters)
celltypes = c("FOLR2_C1Q_Macrophages","cDC2")
lapply(celltypes, function(ct){
  DEG_calculate(pr, ct)
})


Idents(diet_sub_2)=diet_sub_2$Phase_menstrual_reduced
pr=subset(diet_sub_2,idents=c("proliferative"))

celltypes <- unique(pr$seurat_clusters)
celltypes
celltypes = c("FOLR2_C1Q_Macrophages","cDC2","Proliferating_Macrophages",
              "Non-classical_Monocytes","CXCL3_Macrophages","Classical_Monocytes")
lapply(celltypes, function(ct){
  DEG_calculate(pr, ct)
})




DEG_plot<-function(DEG){
  
  #### VOLCANO PLOT
  
  #pdf(paste0(dir_out,cell_type,"_volcano.pdf"))
  #https://biocorecrg.github.io/CRG_RIntroduction/volcano-plots.html
  
  DEG$diffexpressed <- "NO"
  DEG$diffexpressed[DEG$avg_log2FC > 0.25 & DEG$p_val_adj < 0.05] <- "UP"
  DEG$diffexpressed[DEG$avg_log2FC < -0.25 & DEG$p_val_adj < 0.05] <- "DOWN"
  
  # Convert diffexpressed to a factor and set levels
  DEG$diffexpressed <- factor(DEG$diffexpressed, levels = c("DOWN", "NO", "UP"))
  
  # Create a column for labels
  DEG$delabel <- NA
  DEG$delabel[DEG$diffexpressed != "NO"] <- rownames(DEG)[DEG$diffexpressed != "NO"]
  
  # Create ggplot
  p <- ggplot(data = DEG, aes(x = avg_log2FC, y = -log10(p_val), col = diffexpressed, label = delabel)) +
    geom_point(alpha = 0.5) +
    theme_minimal() +
    geom_text_repel(force = 0.5, size = 6) +
    scale_color_manual(values = c("DOWN" = "blue", "NO" = "gray", "UP" = "red")) +
    theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
          axis.title.x = element_text(size = 12)) +
    labs(x = "Down in Endometriosis     Avg Log2FC    Up in Endometriosis ") 
  
  
  # Print the plot
  print(p)
  
  # Close the device
  #dev.off()
  return(p)
}

nf=list.files(dir_out,full.names = T,pattern = "DEG")

nf_deg=lapply(nf,readRDS)
plots=lapply(nf_deg, DEG_plot)
names(plots) <- basename(nf)

# Save plots as PDFs
for (i in seq_along(plots)) {
  pdf(file = paste0(dir_out, "/", names(plots)[i], ".pdf"))
  print(plots[[i]])
  dev.off()
}
