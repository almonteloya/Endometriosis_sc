library("dplyr")
library("decoupleR")
library("Seurat")
library(OmnipathR)

#remotes::install_github('saezlab/omnipathR')

dir_out="~/progenic/"

### Net progenic
net <- decoupleR::get_collectri(organism = 'human', 
                                split_complexes = FALSE)
saveRDS(net,"~/net_collectri.RDS")
net=readRDS("~/net_collectri.RDS")

targets <- unique(net[["target"]])

## Seurat data
obj_s = readRDS("~/merged_data_celltype_all_2025.RDS")

## Subset the data
mat_sub <- obj_s[["RNA"]]@data[rownames(obj_s)[rownames(obj_s) %in% targets], ]
mat_sub <- as.matrix(mat_sub)  

# Run mlm
print("Running ulm")
acts <- decoupleR::run_ulm(mat = mat_sub, 
                           net = net, 
                           .source = 'source', 
                           .target = 'target',
                           .mor='mor', 
                           minsize = 5)

saveRDS(acts,paste0(dir_out,"tf_all_cells.RDS"))

print("saved")

