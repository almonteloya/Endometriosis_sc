## Looking at ferroptiosis pathways 
.libPaths("~/R/milo_env")
.libPaths()

library("fgsea")
library(msigdbr)
library(dplyr)
library(Seurat)

### Getting specific pathways

# NFKB
NFKB_genes <- msigdbr(species = "Homo sapiens", collection = "C2") %>%
  filter(gs_name=="BIOCARTA_NFKB_PATHWAY")

NFKB_genes = NFKB_genes$gene_symbol
# Pathway formating for test
pathway_test=list(NFKB_genes)
names(pathway_test)="NFKB_genes"

## DEG list
dir_in="~/project_endo/10x/merged_XREP/Fix2025/DEG/pristine_disease/broad/"
dir_in2="~/project_endo/10x/merged_XREP/Fix2025/DEG/pristine_disease/immune_broad/proliferative/"
files_deg1=list.files(path = dir_in,pattern = "proliferative_DEG.RDS",full.names = T)
files_deg2=list.files(path = dir_in2,pattern = ".RDS",full.names = T)

files_names1=list.files(path = dir_in,pattern = "proliferative_DEG.RDS",full.names = F)
files_names2=list.files(path = dir_in2,pattern = ".RDS",full.names = F)


files_deg=c(files_deg,files_deg2)
files_names=c(files_names1,files_names2)

DEG_df=lapply(files_deg, readRDS)

## Formating DGE list
gene_list <- lapply(DEG_df, function(x) {
  list_genes <- x$avg_log2FC
  names(list_genes) <- rownames(x)
  return(list_genes)
})


fgsea_results = list()
for (i in 1:length(gene_list)) {
  fgsea_results[[i]] = fgsea(pathways = pathway_test, stats =gene_list[[i]])
  fgsea_results[[i]]$celltype=files_names[[i]]
}

fgsea_results
fgsea_results=do.call(rbind,fgsea_results)
fgsea_results
fgsea_results %>% filter(padj<0.05)
