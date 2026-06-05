
## We modify cellchat original function to select colors and order
library(CellChat)

source("~/cellchat_circleplot_fun.R")



### RUN cellchat_getmatrix

c_obj_sec=readRDS("circle_mat_sec.RDS")

order_celltype= c("Unciliated_Epithelia" ,"Stromal_fibroblast","NK cells","Macrophages",    
                  "Ciliated","CD8+ T cells",  "Monocytes",   "Plasma cells","Lymphatic Endothelia",
                  "Perivascular", "Stressed_T_cells",  "T reg","Innate lymphoid" ,   "V. Endothelia" )   

##### Get the colors
cols <- c("#CC79A7","#1C91D4","#AD7700","#80C7EF",
          "#D5C711","#B14380","#005685")
celltypes=c("Ciliated","V. Endothelia","Immune","Lymphatic Endothelia","Perivascular","Stromal_fibroblast","Unciliated_Epithelia")
names(cols) <- celltypes

type_broad=ifelse(order_celltype %in% celltypes,
                  order_celltype,
                  "Immune")

type_broad <- trimws(type_broad)
type_cols <- cols[type_broad]
type_cols
netVisual_diffInteraction_c_noname(
   c_obj_sec[[2]], c_obj_sec[[1]],
   weight.scale = TRUE,
   measure = "weight",
   top = 0.10,
   color.use = type_cols, order_cell = order_celltype 
)

pdf("~/secretory_circle_plot.pdf")
netVisual_diffInteraction_c_noname(
    c_obj_sec[[2]], c_obj_sec[[1]],
   weight.scale = TRUE,
   measure = "weight",
   top = 0.10,
   color.use = type_cols, order_cell = order_celltype 
 )

netVisual_diffInteraction_c_name(
   c_obj_sec[[2]], c_obj_sec[[1]],
   weight.scale = TRUE,
   measure = "weight",
   top = 0.10,
   comparison = c(2,1),
   color.use = type_cols, order_cell = order_celltype 
)

dev.off()
c_obj_pro=readRDS("circle_mat_pro.RDS")

pdf("proliferative_circle_plot.pdf")

netVisual_diffInteraction_c_noname(
   c_obj_pro[[2]], c_obj_pro[[1]],
   weight.scale = TRUE,
   measure = "weight",
   top = 0.10,
   comparison = c(2,1),
   color.use = type_cols, order_cell = order_celltype 
)




netVisual_diffInteraction_c_name(
   c_obj_pro[[2]], c_obj_pro[[1]],
   weight.scale = TRUE,
   measure = "weight",
   top = 0.10,
   comparison = c(2,1),
   color.use = type_cols, order_cell = order_celltype 
)
dev.off()

