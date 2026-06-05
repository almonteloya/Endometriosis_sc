### macrophages annotation
## Based on the subset data


library(Seurat)
library(harmony)
library(dittoSeq)

dir_out <- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/immune_specific/macrophages/'

S_object <- readRDS(file = paste0(dir_out,"subset_0903.rds"))
S_object$res_02 = S_object$seurat_clusters

diet_sub <- DietSeurat(S_object)
diet_sub <- NormalizeData(diet_sub)
diet_sub <- FindVariableFeatures(diet_sub, selection.method = "vst", nfeatures = 3000)
diet_sub <- ScaleData(diet_sub, features = VariableFeatures(diet_sub))
diet_sub <- RunPCA(diet_sub)
ElbowPlot(diet_sub)

set.seed(2026)
diet_sub <- harmony::RunHarmony(diet_sub, group.by.vars = "LIBRARY", reduction = "pca", dims.use = 1:20)
diet_sub <- RunUMAP(diet_sub, reduction = "harmony", dims = 1:20)
diet_sub <- FindNeighbors(diet_sub, reduction = "harmony", dims = 1:20,k.param=13)
diet_sub <- FindClusters(diet_sub, resolution = 0.3)
dittoDimPlot(diet_sub, "seurat_clusters")

c1=diet_sub


###________ Mergiing cluster 5and 6
levels(c1$seurat_clusters)=c("0","1","2", "3" ,"4", "5", "5" ,"7","8")
dittoDimPlot(c1, "seurat_clusters")

#####_______ Filtering low quality cluster cluster
Idents(c1)=c1$seurat_clusters
filter_c <- subset(c1, idents = c(0,1,2,3,4,5,8))
dittoDimPlot(filter_c, "seurat_clusters")
filter_c$seurat_clusters <- droplevels(filter_c$seurat_clusters)




## Check markers
folr2=c("FOLR2", "C1QA", "C1QB","LYVE1","TIMD4")
classical_mono=c( "S100A8", "TREM1", "VCAN")
cd2=c("CD1C", "CLEC10A", "HLA-DQB1")
prolif=c(  "TOP2A", "MKI67", "CDK1")
non_classical=c("FCGR3A", "LILRB2", "SMIM25")
SSp1=c(  "MARCO", "CXCL5", "SPP1")
CXCL3_macro=c("CXCL1" ,"CXCL3" ,"CCL3",  "IL1A")
genes <- c( folr2, classical_mono, cd2, prolif,non_classical,SSp1,CXCL3_macro)
Idents(filter_c)=filter_c$seurat_clusters
print(DotPlot(filter_c, features = unique(genes), dot.scale = 6) +
        scale_color_gradient2(low = "blue", mid = "white", high = "red") +
        theme(axis.text.x = element_text(size = 8, angle = 70, vjust = 0.5, hjust = .5))  +
        theme(
          legend.title = element_text(size = 16),
          legend.text  = element_text(size = 14),
        ))


### rename
levels(filter_c$seurat_clusters)=c("FOLR2_C1Q_Macrophages",
                                  "cDC2",
                                   "Classical_Monocytes",
                                   "Proliferating_Macrophages",
                                  "CXCL3_Macrophages",
                                   "Non-classical_Monocytes",
                                   "SPP1_Macrophages")



dittoDimPlot(filter_c, "seurat_clusters",  color.panel = dittoColors()[c(17,5,6,7,8,9,10,11)]) + ggtitle("Macrophages and Monocytes")


genes <- c( folr2, cd2,classical_mono, prolif,CXCL3_macro,non_classical,SSp1)
Idents(filter_c)=filter_c$seurat_clusters

pdf(paste0(dir_out,"dotplot.pdf"),height = 4, width =8)
print(DotPlot(filter_c, features = unique(genes), dot.scale = 6) +
        scale_color_gradient2(low = "blue", mid = "white", high = "red") +
        theme(axis.text.x = element_text(size = 8, angle = 70, vjust = 0.5, hjust = .5))  +
        theme(
          legend.title = element_text(size = 16),
          legend.text  = element_text(size = 14),
        ))
dev.off()

saveRDS(filter_c,paste0(dir_out,"myeloid_res03_0317.rds"))

