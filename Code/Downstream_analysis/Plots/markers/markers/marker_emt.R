#### EMT markers

## Epihtelial
dir_in <- '~/seurat_objects/'
s_obj <- readRDS(sprintf("%s/Epithelial_obj_2025.RDS",dir_in))
metadata =readRDS(sprintf("%s/metadata/epithelial_meta.RDS",dir_in))
s_obj@meta.data=metadata

Idents(s_obj)=(s_obj$celltype_new)

##### EMT 
top_emt_tf_genes <- c("SNAI1","SNAI2",   "ZEB1","ZEB2","TWIST1", "TWIST2")
keratin_genes<-c("OCLN", "KRT18", "KRT19","KRT8")
MSM <- c("VIM", "FN1", "CDH2", "MMP2", "MMP9", "SPARC", "COL1A1")
EMTall=c(top_emt_tf_genes,MSM,keratin_genes)

pdf("~/Emt.pdf",
    height = 3)
DotPlot(s_obj, features = EMTall, dot.scale = 6, cols = c("yellow", "red")) +
  labs(x = NULL, y = NULL) +
  theme(
    axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5, hjust = 1)
  ) +
  ggtitle("EMT markers") +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish   
  )
dev.off()
