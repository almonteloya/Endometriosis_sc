## Get Progeny matrix


library("dplyr")
library("decoupleR")
library("Seurat")
library(OmnipathR)

dir_in=DIRIN
dir_out=DIROUT
  


progenic_decoupler = function(celltypes){
## Seurat data
obj_s = readRDS(paste0(dir_in,celltypes))
## Subset the data
mat_sub <- obj_s[["RNA"]]@data[rownames(obj_s)[rownames(obj_s) %in% targets], ]
mat_sub <- as.matrix(mat_sub)  
# Run mlm
print("Running mlm")
acts <- decoupleR::run_mlm(mat = mat_sub, 
                           net = net, 
                           .source = 'source', 
                           .target = 'target',
                           .mor = 'weight', 
                           minsize = 5)

saveRDS(acts,paste0(dir_out,"Pro_",celltypes))
}

### Net progenic
net <- decoupleR::get_progeny(organism = 'human', top = 500)
head(net)
targets <- unique(net[["target"]])


## Celltypes
CT=c("Stromal_obj_2025.RDS",
     "Epithelial_obj_2025.RDS",
     "merged_data_celltype_all_2025.RDS",
     "Immune_obj_2025.RDS")

lapply(CT,progenic_decoupler)


