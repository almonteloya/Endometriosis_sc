### Obtain weight matrix
## Cellchat


library(dplyr)
library(ggplot2)
library(svglite)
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


dir_out="~/Fig6/"
dir_pristine="~/cellchat/"

condi<-c("disease_secretory","control_sec")
cellchat_objs <- lapply(condi,read_process)
## fixing a problem with the columns
common_names <- c("labels","Condition","Patient_id", "Phase")
colnames(cellchat_objs[[2]]@meta) <- common_names
colnames(cellchat_objs[[1]]@meta) <- common_names
names(cellchat_objs) <-condi 


## Merge
cellchat<- mergeCellChat(cellchat_objs, add.names = condi, cell.prefix = TRUE)
levels(cellchat@meta$labels)


### Getting communication weights
obj1 <- cellchat@net[[condi[1]]]$weight
obj2 <- cellchat@net[[condi[2]]]$weight


# change names for printing
rownames(obj1)=c("Unciliated_Epithelia","Stromal_fibroblast"  , "NK cells",
                 "V. Endothelia","Macro.","Ciliated",
                "CD8+ T cells ","Monocytes","Plasma cells","Lymphatic Endothelia","Perivascular",
                "Stressed_T_cells" , "T reg","Innate lymphoid")
colnames(obj1)= c("Unciliated_Epithelia","Stromal_fibroblast"  , "NK cells",
                "V. Endothelia","Macro.","Ciliated",
                "CD8+ T cells ","Monocytes","Plasma cells","Lymphatic Endothelia","Perivascular",
                "Stressed_T_cells" , "T reg","Innate lymphoid")

rownames(obj2)= c("Unciliated_Epithelia", "Stromal_fibroblast", "NK cells",
                                "V. Endothelia", "Perivascular", "Macro.",
                                "CD8+ T cells ", "Ciliated", "Innate lymphoid", "T reg",
                                "Monocytes", "Stressed_T_cells", "Lymphatic Endothelia", "Plasma cells")

colnames(obj2)= c("Unciliated_Epithelia", "Stromal_fibroblast", "NK cells",
                  "V. Endothelia", "Perivascular", "Macro.",
                  "CD8+ T cells ", "Ciliated", "Innate lymphoid", "T reg",
                  "Monocytes", "Stressed_T_cells", "Lymphatic Endothelia", "Plasma cells")



## Getting the data for ploting specific pathways
communication_data_specific_P <- subsetCommunication(cellchat,thresh=0.05,slot.name = "netP")
communication_data_specific_LR <- subsetCommunication(cellchat,thresh=0.05,slot.name = "net")




saveRDS(communication_data_specific_P,paste0(dir_pristine,"cellchat_mat_pathway_secretory.RDS"))
saveRDS(communication_data_specific_LR,paste0(dir_pristine,"cellchat_mat_LR_secretory.RDS"))


###--- Now proliferative
condi<-c("disease_proliferative","control_pro")


cellchat_objs <- lapply(condi,read_process)
## fixing a problem with the columns
common_names <- c("labels","Condition","Patient_id", "Phase")
colnames(cellchat_objs[[2]]@meta) <- common_names
colnames(cellchat_objs[[1]]@meta) <- common_names
names(cellchat_objs) <-condi 

## Merge
cellchat<- mergeCellChat(cellchat_objs, add.names = condi, cell.prefix = TRUE)

### Getting communication weights
obj1 <- cellchat@net[[condi[1]]]$weight
obj2 <- cellchat@net[[condi[2]]]$weight


# change names
cell_types <- c("CD8+ T cells", "Unciliated_Epithelia", "Stromal_fibroblast",
                "T reg", "NK cells", "Ciliated", "Macrophages", 
                "Perivascular", "Plasma cells", "Monocytes", 
                "V. Endothelia", "Innate lymphoid", "Stressed_T_cells", "Lymphatic Endothelia")

rownames(obj1)=cell_types

colnames(obj1)= cell_types


cell_types2 <- c(
  "Unciliated_Epithelia", "Stromal_fibroblast", "CD8+ T cells", "NK cells",
  "V. Endothelia", "Ciliated", "Plasma cells", "Monocytes",
  "T reg", "Macrophages", "Lymphatic Endothelia", "Perivascular",
  "Innate lymphoid", "Stressed_T_cells"
)

rownames(obj2)=cell_types2

colnames(obj2)= cell_types2


## Getting the data for ploting specific pathways
communication_data_specific_P <- subsetCommunication(cellchat,thresh=0.05,slot.name = "netP")
communication_data_specific_LR <- subsetCommunication(cellchat,thresh=0.05,slot.name = "net")



saveRDS(communication_data_specific_P,paste0(dir_pristine,"cellchat_mat_pathway_proliferative.RDS"))
saveRDS(communication_data_specific_LR,paste0(dir_pristine,"cellchat_mat_LR_proliferative.RDS"))

