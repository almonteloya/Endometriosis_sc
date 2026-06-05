## Looking at ferroptiosis pathways 
.libPaths("~/R/milo_env")
.libPaths()

library("fgsea")
library(msigdbr)
library(dplyr)
library(Seurat)

### Getting specific pathways

# Hallmark
Heme_matabolism <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  filter(gs_name=="HALLMARK_HEME_METABOLISM")
Heme_matabolism=Heme_matabolism$gene_symbol
#GSEA
ferroptosis <- msigdbr(species = "Homo sapiens", collection = "C5",subcollection="GO:BP") %>%
  filter(gs_name=="GOBP_FERROPTOSIS")
ferroptosis = ferroptosis$gene_symbol
# Pathway formating for test
pathway_test=list(ferroptosis,Heme_matabolism)
names(pathway_test)=c("ferroptosis","Heme_matabolism")


## DEG list
dir_in="~/project_endo/10x/merged_XREP/Fix2025/DEG/pristine_disease/broad/"
files_deg=list.files(path = dir_in,pattern = ".RDS",full.names = T)
files_names=list.files(path = dir_in,pattern = ".RDS",full.names = F)
DEG_df=lapply(files_deg, readRDS)

## Formating DGE list
gene_list <- lapply(DEG_df, function(x) {
  list_genes <- x$avg_log2FC
  names(list_genes) <- rownames(x)
  return(list_genes)
})


fgsea_results = list()
for (i in 1:10) {
  fgsea_results[[i]] = fgsea(pathways = pathway_test, stats =gene_list[[i]])
  fgsea_results[[i]]$celltype=files_names[[i]]
}

fgsea_results
fgsea_results=do.call(rbind,fgsea_results)
fgsea_results %>% filter(padj<0.05)
