### Plot interactions based on weigthmatrix
### RUN cellchat_getmatrix to obtain the matrix
# We already have them separated by phase and condition 
### This is for proliferative but we can dot the same for secretory 

library(dplyr)
library(ggplot2)
library(tidyr)



c_obj=readRDS("~/circle_mat_pro.RDS")
obj1m=c_obj[[1]]
obj2m=c_obj[[2]]



common_rows <- intersect(rownames(obj1m), rownames(obj2m))
common_cols <- intersect(colnames(obj1m), colnames(obj2m))
obj1m <- obj1m[common_rows, common_cols]
obj2m <- obj2m[common_rows, common_cols]
net.diff <- obj1m -obj2m 
net <- net.diff
print(net)
write.csv(as.data.frame(net),file ="~/proliferative_matrix.csv",
          quote = F,col.names = T, row.names = T)

net=as.matrix(read.csv("~/project_endo/10x/merged_XREP/Fix2025/cellchat/secretory_matrix.csv",row.names = 1))
net[abs(net) < stats::quantile(abs(net), probs = 1 - 1)] <- 0


# Compute sums for each row
summary_table <- data.frame(
  Celltype = rownames(net),
  UP_endo = apply(net, 1, function(x) sum(x[x > 0])),
  Down_endo = apply(net, 1, function(x) sum(x[x < 0]))
)

long_table <- pivot_longer(summary_table, cols = c(UP_endo, Down_endo),
                           names_to = "Regulation", values_to = "Value")

long_table

long_table <- long_table %>%
  group_by(Celltype) %>%
  mutate(Total_abs = sum(abs(Value))) %>%
  ungroup()
long_table

long_table$Celltype_2=gsub("_", " ", long_table$Celltype)

long_table <- long_table %>%
  group_by(Celltype_2) %>%
  mutate(Total_abs = sum(abs(Value))) %>%
  ungroup()

pl <- ggplot(long_table, aes(
  x = reorder(Celltype_2, Total_abs),
  y = Value,
  fill = Regulation
)) +
  
  geom_bar(stat = "identity", width = 0.7) +
  
  geom_text(
    aes(label = ifelse(abs(Value) < 0.5, "", round(abs(Value), 2))),
    position = position_stack(vjust = 0.5),
    size = 5,
    color = "black"
  )+
  
  geom_hline(yintercept = 0, linewidth = 0.5) +
  
  coord_flip() +
  
  theme_minimal() +
  theme(axis.text.y = element_text(size = 15)) +
  
  labs(
    title = "Ligand-Receptor Weight",
    x = "Cell Type",
    y = "Sum of LR"
  ) +
  
  scale_fill_manual(values = c(
    "UP_endo" = "tomato",
    "Down_endo" = "steelblue"
  ))


pdf("/~/barplot_prolif.pdf",width = 8)
print(pl)
dev.off()




source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/Supplemental/"
write.csv(pl$data,
          file = paste0(source_data_out, "SFig24A.csv"),
          row.names = FALSE,quote = F)
dev.off()
