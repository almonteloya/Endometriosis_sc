### Exploring top ligand -receptor pairs
## proliferative

library(dplyr)
library(ggplot2)
library(tidyr)

dir_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/reviews/cellchat/"
dir_pristine="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/cellchat/"

###
CC_LR <- readRDS(paste0(dir_pristine,"cellchat_mat_LR_proliferative.RDS"))

CC_LR_1 <- readRDS(paste0(dir_pristine,"cellchat_mat_pathway_proliferative.RDS"))

### ------Ligand receptor  Cellchat

## Get the receptor names of the top pathways

LR=CC_LR[[2]] %>% 
  filter(source == "Stromal_fibroblast") %>% 
  #filter(pathway_name %in% c("MK","CXCL")) %>% 
  filter(pathway_name %in% c("MK")) %>%
 # filter(pathway_name %in% c("CLEC")) %>% 
  #filter(pathway_name %in% c("CXCL")) %>%
  dplyr::select(c("ligand", "receptor","pathway_name")) %>% 
  unique()
LR

df_new <- LR %>%
  separate_rows(receptor, sep = "_")

df_new
LR_ligand=unique(df_new$ligand)
LR_receptor=unique(df_new$receptor)

##----- Now we have the LR of the top athways
## We can plot their expression in the seurat object




library(spatstat.core)
library(Seurat)


dir_in="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/"
merged_data_sub<-readRDS(paste0(dir_in,"merged_data_cellchat.RDS"))
merged_data_sub_meta=readRDS(paste0(dir_in,"metadata/metadata_merged_cellchat.RDS"))
merged_data_sub@meta.data=merged_data_sub_meta
## some of the celltypes are not present in all of the data sets
Idents(merged_data_sub)<-merged_data_sub$immune_alltype_3
merged_data_sub <- subset(merged_data_sub, idents= c("cDC1","MAST","PD C"), invert=TRUE)

proliferative_subset<-subset(merged_data_sub, subset = Phase_menstrual_reduced =="proliferative")
rm(merged_data_sub)
gc()

LR_pairs=c(LR_ligand,LR_receptor)

celltype_factor = factor(proliferative_subset$immune_alltype_3)
levels(celltype_factor)= c("CD8Tcells ","Ciliated","VEndothelia","Innatelymphoid","LymphaticEndothelia",           
                           "Macrophages","Monocytes","NKcells","Plasmacells","Perivascular",       
                           "StressedTcells","StromalFibroblast","Treg","UnciliatedEpithelia")


LR_pairs
Idents(proliferative_subset)=celltype_factor

proliferative_subset$cell_name=Idents(proliferative_subset)


proliferative_subset@meta.data %>% select(cell_name,"immune_alltype_3") %>%  unique()

proliferative_subset@meta.data <- proliferative_subset@meta.data %>% mutate(condition_control2=recode(condition_control,
                                                                                                      "disease"="Disease",
                                                                                                      "Pristine_control"="Healthy"))


dp=DotPlot(proliferative_subset, features = LR_pairs, dot.scale = 6, cols = c("darkgreen", "gold"), 
           split.by = "condition_control2") +
  theme(axis.text.x = element_text(size = 8, angle =90, vjust = 0.5, hjust = )) +
  ggtitle("Expression of TOP LR proliferative") +
  xlab("")

#pdf(paste0(dir_out,"LR_perivascular.pdf"))
print(dp)
dev.off()



####_____ Now doing our own plotting


library(dplyr)
library(tidyr)
library(tidyverse)
library(ggplot2)

#genes <- c("CXCL8","CXCL12","MDK","ACKR1","CXCR4","ACKR3","SDC2","SDC4","ITGA6")
genes <- c("MDK","SDC2","SDC4","ITGA6","ITGB1","LRP1","NCL","ITGA6","ITGA4")
genes=LR_pairs
avg_exp <- AverageExpression(
  proliferative_subset,
  features = genes,
  group.by = c("condition_control2", "cell_name")
)
avg_mat <- avg_exp$RNA



### Avergate matrix
df_long <- avg_mat %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "group",
    values_to = "avg_expression"
  ) %>%
  separate(group, into = c("condition", "celltype"), sep = "_")
df_long

## Percent_expressed
pct_exp <- FetchData(
  proliferative_subset,
  vars = c("condition_control2", "cell_name", genes)
) %>%
  pivot_longer(
    cols = all_of(genes),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(expressed = expression > 0)
pct_exp=pct_exp %>%
  group_by(condition_control2, cell_name, gene) %>%
  summarise(
    pct_exp = mean(expressed) * 100,
    .groups = "drop"
  )

pct_exp
colnames(pct_exp)=c("condition","celltype","gene","pct_exp")

## We can join percent and avg
df_plot <- df_long %>%
  left_join(pct_exp, by = c("gene", "condition", "celltype"))
df_plot


df_plot <- df_plot %>%
  group_by(gene) %>%
  mutate(scaled_expr = scale(avg_expression) %>% as.numeric()) %>%
  ungroup()


## Calculate logF change avarage expression

df_fc <- df_plot %>%
  select(gene, celltype, condition, avg_expression) %>%
  pivot_wider(names_from = condition, values_from = avg_expression) %>%
  mutate(
    logFC = log2((Disease + 1) / (Healthy + 1))
  )

df_fc

### Specific order
fgene <- factor(df_fc$gene, 
                levels = c("MDK","SDC4", "SDC2",  "NCL", 
                           "LRP1", "ITGB1","ITGA4","ITGA6"))

df_fc$gene_f=fgene

df_fc=df_fc %>% mutate(LR=ifelse(gene %in% LR_ligand,
                        "Ligand","Receptor"))
df_fc$gene_f <- forcats::fct_reorder(df_fc$gene_f, df_fc$LR)




#pdf(paste0(dir_out,"MK_transcription.pdf"))
pl=(ggplot(df_fc, aes(x = gene_f, y = celltype, fill = logFC)) +
  geom_point(alpha = 1, shape = 21, color = "black",size=6) +
  scale_size_continuous(range = c(3, 10)) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Log2FC difference in gene expression MK pathway",
    x = "Gene",
    y = "Cell Type",
    fill = "Log2FC"))

    dev.off()

    
    source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/Supplemental/"
    write.csv(df_fc,
              file = paste0(source_data_out, "SFig23E.csv"),
              row.names = FALSE,quote = F)
    dev.off()
    
####_____ Second plot


library(dplyr)
library(tidyr)
library(tidyverse)
library(ggplot2)

genes <- c("CXCL8","CXCL12","CXCL2","ACKR1","CXCR4","ACKR3")

avg_exp <- AverageExpression(
  proliferative_subset,
  features = genes,
  group.by = c("condition_control2", "cell_name")
)
avg_mat <- avg_exp$RNA



### Avergate matrix
df_long <- avg_mat %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "group",
    values_to = "avg_expression"
  ) %>%
  separate(group, into = c("condition", "celltype"), sep = "_")
df_long

## Percent_expressed
pct_exp <- FetchData(
  proliferative_subset,
  vars = c("condition_control2", "cell_name", genes)
) %>%
  pivot_longer(
    cols = all_of(genes),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(expressed = expression > 0)
pct_exp=pct_exp %>%
  group_by(condition_control2, cell_name, gene) %>%
  summarise(
    pct_exp = mean(expressed) * 100,
    .groups = "drop"
  )

pct_exp
colnames(pct_exp)=c("condition","celltype","gene","pct_exp")

## We can join percent and avg
df_plot <- df_long %>%
  left_join(pct_exp, by = c("gene", "condition", "celltype"))
df_plot 


df_plot <- df_plot %>%
  group_by(gene) %>%
  mutate(scaled_expr = scale(avg_expression) %>% as.numeric()) %>%
  ungroup()

df_plot[df_plot$gene=="CXCR4" & df_plot$celltype=="NKcells",]

## Calculate logF change avarage expression

df_fc <- df_plot %>%
  select(gene, celltype, condition, avg_expression) %>%
  pivot_wider(names_from = condition, values_from = avg_expression) %>%
  mutate(
    logFC = log2((Disease + 1) / (Healthy + 1))
  )

df_fc

### Specific order
fgene <- factor(df_fc$gene, 
                levels = c("CXCL12", "CXCL2", "CXCL8", "ACKR1", "ACKR3", "CXCR4"))

df_fc$gene_f=fgene



#pdf(paste0(dir_out,"CXCL_transcription.pdf"))
ggplot(df_fc, aes(x = gene_f, y = celltype, fill = logFC)) +
  geom_point(alpha = 1, shape = 21, color = "black",size=6) +
  scale_size_continuous(range = c(3, 10)) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Log2FC difference in gene expression CXCL pathway",
    x = "Gene",
    y = "Cell Type",
    fill = "Log2FC",
    size = "Log2FC"
  )
dev.off()

