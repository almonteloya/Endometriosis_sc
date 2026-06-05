####---- Pathway plots
### Proliferative  


.libPaths()
library(dplyr)
library(CellChat)


CellChatDB.use <- CellChatDB.human
read_process <- function(x){
  ## Read objects and finish some extra processing 
  print(paste0(dir_pristine, x,"_cellchat_obj.RDS"))
  cellchat <- readRDS(paste0(dir_pristine, x,"_cellchat_obj.RDS"))
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat) 
  ## Extra analysys
  cellchat <- netAnalysis_computeCentrality(cellchat)
  cellchat
}


dir_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/reviews/cellchat/v2/"
dir_pristine="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/cellchat/"

condi<-c("disease_proliferative","control_pro")
cellchat_objs <- lapply(condi,read_process)
## fixing a problem with the columns
common_names <- c("labels","Condition","Patient_id", "Phase")
colnames(cellchat_objs[[2]]@meta) <- common_names
colnames(cellchat_objs[[1]]@meta) <- common_names
names(cellchat_objs) <-condi 

## Merge
cellchat<- mergeCellChat(cellchat_objs, add.names = condi, cell.prefix = TRUE)


dir_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Fig6/"
dir_pristine="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/cellchat/"

communication_data_specific =readRDS(paste0(dir_pristine,"cellchat_mat_pathway_proliferative.RDS"))

d_s<-communication_data_specific$disease_proliferative
c_s<-communication_data_specific$control_pro



### Plotting Perivascualr
## Control
st_c<-c_s %>% filter (source == "Stromal_fibroblast") 
st_c$conditon<-"Control"
##Disease
st_d<-d_s %>% filter (source == "Stromal_fibroblast") 
st_d$conditon<-"Disease"

d_s<- data.frame(rbind(st_c,st_d))


#### 

#Merging both dataframes by Target and Pathway
merged_df <- merge(st_d, st_c, by = c('target', 'pathway_name'), suffixes = c('_df1', '_df2'), all = TRUE)

# Replace NA with 0 for the missinng pathwys
merged_df[is.na(merged_df)] <- 0

## Addding a pseudocount 
merged_df$prob_df1_pseudo<-merged_df$prob_df1 + .0001
merged_df$prob_df2_pseudo<-merged_df$prob_df2 + .0001

## Calculate logF change
merged_df$Probability_Log2_Ratio <- log2(merged_df$prob_df1_pseudo / merged_df$prob_df2_pseudo)


### Adding the pathway classification

Com <- subsetCommunication(cellchat,thresh=.05,slot.name = "net")
path_annotation<- data.frame(pathway_name=Com$disease_proliferative$pathway_name,
                             annotation=Com$disease_proliferative$annotation)
path_annotation2<- data.frame(pathway_name=Com$control_pro$pathway_name,
                              annotation=Com$control_pro$annotation)

path_anno<-rbind(path_annotation,path_annotation2)
path_anno<-path_anno[!duplicated(path_anno), ]

merged_df2<-left_join(merged_df,
                      path_anno,
                      by = c("pathway_name"))

merged_df2$target[merged_df2$target=="Smooth_muscle"] = "Perivascular"
merged_df2$target[merged_df2$target=="Endothelia"] = "Vascular Endothelia"
merged_df2$target[merged_df2$target=="Lymphatic"] = "Lymphatic Endothelia"

merged_df2$target <- gsub("_", " ", merged_df2$target)
bplot <- ggplot(merged_df2, aes(x = target, y = pathway_name, fill = Probability_Log2_Ratio)) +
  geom_point(shape = 21, size = 4, stroke = 1, color = "gray", alpha = 0.7) +
  labs(x = "Target", y = "Pathway Name", fill = "") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5)
  ) +
  scale_fill_gradient2(midpoint = 0, low = "blue", mid = "white", high = "red") +
  facet_grid(annotation ~ ., scales = "free", space = "free") + ggtitle("Stromal proliferative")

bplot
pdf(paste0(dir_out,"Stromal_proliferative.pdf"),height = 8,width = 4.5)
bplot
dev.off()




####------ L-R interactions

VB<-netVisual_bubble(cellchat, sources.use = "Stromal_fibroblast",comparison = c(2,1), angle.x = 90,
                     thresh=0.05,return.data = T)


VB$gg.obj
dev.off()


VB_df<-VB$communication
VB_df$target_dataset <- paste(VB_df$target,VB_df$dataset)

VB_df$target_dataset <- sub("Smooth_muscle", "Perivascular", VB_df$target_dataset)
VB_df$target_dataset <- sub("Lymphatic", "Lymphatic Endothelia", VB_df$target_dataset)
VB_df$target_dataset <- sub("^Endothelia", "Vascular Endothelia", VB_df$target_dataset)


VB_df



VB_df_filtered<-VB_df[VB_df$pathway_name %in% c("MK","CXCL"),]
VB_df_filtered

VB_df_filtered$target_dataset <- sub("control_pro", "control", VB_df_filtered$target_dataset)
VB_df_filtered$target_dataset <- sub("disease_proliferative", "disease", VB_df_filtered$target_dataset)

VB_df_filtered$target_dataset <- gsub("_", " ", VB_df_filtered$target_dataset)

LRPLOT <- ggplot(VB_df_filtered, aes(x = target_dataset, y = interaction_name_2, color =prob)) +
  geom_point(alpha = 0.7,size=3) +  # Adjust the transparency of the bubbles
  scale_color_gradient(low = "lightblue", high = "red") +  # Gradient color from blue to red
  labs(x = "Target", y = "Ligand Receptor", color = "Prob.") +  # Correct usage of labs for axis and legend titles
  theme_minimal() +  # Use a minimal theme
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),  # Rotate x-axis text
    axis.text.y = element_text(size = 13),  # Adjust y-axis text size
    plot.title = element_text(hjust = 0.5)) +
  facet_grid(. ~ target, scales = "free_x", space = "free_x") 
LRPLOT
pdf(paste0(dir_out,"Stromal_MDK.pdf"),height =5,width =8)
LRPLOT
dev.off()





