### Subseting macrophages
## Plotting different resolutions

library(Seurat)
library(harmony)
library(dittoSeq)

dir2 <- '~/seurat_objects/'
dir_out <- '~macrophages/'

S_object <- readRDS(file = paste0(dir2,"Immune_obj_2026.RDS"))
Idents(S_object) <- S_object$immune_agregate1

cell_type <- c("Macrophages","Monocytes")
macro_s <- subset(S_object, idents = cell_type)

diet_sub <- DietSeurat(macro_s)
diet_sub <- NormalizeData(diet_sub)
diet_sub <- FindVariableFeatures(diet_sub, selection.method = "vst", nfeatures = 3000)
diet_sub <- ScaleData(diet_sub, features = VariableFeatures(diet_sub))
diet_sub <- RunPCA(diet_sub)
ElbowPlot(diet_sub)

set.seed(2026)
diet_sub <- harmony::RunHarmony(diet_sub, group.by.vars = "LIBRARY", reduction = "pca", dims.use = 1:20)
diet_sub <- RunUMAP(diet_sub, reduction = "harmony", dims = 1:20)
diet_sub <- FindNeighbors(diet_sub, reduction = "harmony", dims = 1:20)
diet_sub <- FindClusters(diet_sub, resolution = 0.2)
dittoDimPlot(diet_sub, "Patient_id") + ggtitle("Macrophages and Monocytes")

dittoDimPlot(diet_sub, "seurat_clusters") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "immune_agregate1") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "LIBRARY") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "Phase_menstrual_reduced") + ggtitle("Macrophages and Monocytes")

markers <- c("CD68","MS4A7","CD14","CSF1R","PTPRC","GNLY","NKG7","KLRD1","WFDC2")
for (m in markers) {
  print(dittoSeq::dittoPlot(diet_sub, var = m, plots = "vlnplot", 
                            group.by = "seurat_clusters"))
}

c1=diet_sub
#####_______ Filtering other cluster
Idents(diet_sub) <- diet_sub$seurat_clusters

filter_c <- subset(diet_sub, idents = c(0,1,2,3,5))

diet_sub <- DietSeurat(filter_c)
diet_sub <- NormalizeData(diet_sub)
diet_sub <- FindVariableFeatures(diet_sub, selection.method = "vst", nfeatures = 3000)
diet_sub <- ScaleData(diet_sub, features = VariableFeatures(diet_sub))
diet_sub <- RunPCA(diet_sub)
ElbowPlot(diet_sub)

set.seed(2026)
diet_sub <- harmony::RunHarmony(diet_sub, group.by.vars = "LIBRARY", reduction = "pca", dims.use = 1:20)
diet_sub <- RunUMAP(diet_sub, reduction = "harmony", dims = 1:20)
diet_sub <- FindNeighbors(diet_sub, reduction = "harmony", dims = 1:20)
diet_sub <- FindClusters(diet_sub, resolution = 0.2)

dittoDimPlot(diet_sub, "seurat_clusters") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "immune_agregate1") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "condition_full_reduced") + ggtitle("Macrophages and Monocytes")

dittoDimPlot(diet_sub, "LIBRARY") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "Phase_menstrual_reduced") + ggtitle("Macrophages and Monocytes")

markers <- c("CD68","MS4A7","CD14","CSF1R","PTPRC","GNLY","NKG7","KLRD1","WFDC2")
for (m in markers) {
  print(dittoSeq::dittoPlot(diet_sub, var = m, plots = "vlnplot", 
                            group.by = "seurat_clusters"))
}




c2=diet_sub
#####_______ Filtering other cluster
Idents(diet_sub) <- diet_sub$seurat_clusters

filter_c <- subset(diet_sub, idents = c(0,1,2,4,5,6,7))

diet_sub <- DietSeurat(filter_c)
diet_sub <- NormalizeData(diet_sub)
diet_sub <- FindVariableFeatures(diet_sub, selection.method = "vst", nfeatures = 3000)
diet_sub <- ScaleData(diet_sub, features = VariableFeatures(diet_sub))
diet_sub <- RunPCA(diet_sub)
ElbowPlot(diet_sub)

set.seed(2026)
diet_sub <- harmony::RunHarmony(diet_sub, group.by.vars = "LIBRARY", reduction = "pca", dims.use = 1:20)
diet_sub <- RunUMAP(diet_sub, reduction = "harmony", dims = 1:20)
diet_sub <- FindNeighbors(diet_sub, reduction = "harmony", dims = 1:20,k.param=15)
diet_sub <- FindClusters(diet_sub, resolution = 0.2)

dittoDimPlot(diet_sub, "seurat_clusters") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "immune_agregate1") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "condition_full_reduced") + ggtitle("Macrophages and Monocytes")

dittoDimPlot(diet_sub, "LIBRARY") + ggtitle("Macrophages and Monocytes")
dittoDimPlot(diet_sub, "Phase_menstrual_reduced") + ggtitle("Macrophages and Monocytes")


saveRDS(diet_sub,paste0(dir_out,"subset_0903.rds"))
markers <- c("CD68","MS4A7","CD14","CSF1R","PTPRC","GNLY","NKG7","KLRD1","WFDC2")
for (m in markers) {
  print(dittoSeq::dittoPlot(diet_sub, var = m, plots = "vlnplot", 
                            group.by = "seurat_clusters"))
}



markers <- FindAllMarkers(diet_sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)  %>% as.data.frame()-> top5

print(DotPlot(diet_sub, features = unique(top5$gene), dot.scale = 6) +
        scale_color_gradient2(low = "blue", mid = "white", high = "red") +
        theme(axis.text.x = element_text(size = 8, angle = 70, vjust = 0.5, hjust = .5)))

markers %>%
  group_by(cluster) %>%
  top_n(n = 50, wt = avg_log2FC)  %>% as.data.frame()-> top50

write.csv(top50,file=paste0(dir_out,"res_03.csv"),quote = F )

#####  markers
genes <- c(
  "FOLR2", "C1QA", "C1QB","LYVE1","TIMD4",
  "CD1C", "CLEC10A", "HLA-DQB1",
  "S100A8", "TREM1", "VCAN",
  "TOP2A", "MKI67", "CDK1",
  "FCGR3A", "LILRB2", "SMIM25",
  "MARCO", "CXCL5", "SPP1"
)

print(DotPlot(diet_sub, features = unique(genes), dot.scale = 6) +
        scale_color_gradient2(low = "blue", mid = "white", high = "red") +
        theme(axis.text.x = element_text(size = 8, angle = 70, vjust = 0.5, hjust = .5)))

### Change names

levels(diet_sub$seurat_clusters)=c("FOLR2_C1Q_Macrophages",
                   "Classical_Monocytes",
                   "cDC2",
                   "Proliferating_Macrophages",
                   "Non-classical_Monocytes",
                   "SPP1_Macrophages")

dittoDimPlot(
  diet_sub,
  "seurat_clusters",
  color.panel = dittoColors()[c(17,5,6,7,8,9)]
) +
  theme(
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 14),
  )+  ggtitle("Macrophages and Monocytes")

