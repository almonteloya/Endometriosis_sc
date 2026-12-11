## cluster compostion
## Broad celltypes
.libPaths("/c4/home/almonteloya/R/decoupleR_tf/")
library(ggplot2)
library(Seurat)
library(dittoSeq)
library(dplyr)
library(writexl)
dir_in='/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/'
dir_out<- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/SFig8/'
source_data_out <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"
dir.create(dir_out)

s_obj = readRDS(file=paste0(dir_in,"Stromal_obj_2026.RDS"))
st_obj_meta=readRDS("/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/metadata/stromal_meta_2026.RDS")
s_obj@meta.data=st_obj_meta
s_obj$annotation_updated<-s_obj$celltype_new

### Now cluster compostions


make_meta_barplot = function(sobj, feature, cluster, col_vec){
  sobj@meta.data %>%
    dplyr::select({{feature}}, {{cluster}}) %>% na.omit() %>%
    dplyr::rename(cluster={{cluster}}) %>%
    ggplot(aes(x=cluster, fill={{feature}}))+
    geom_bar(position="fill")+
    theme_bw()+
    scale_fill_manual(values=dittoColors(length(unique(sobj@meta.data %>% pull({{feature}})))))+
    theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.2),
          axis.title.x=element_blank())+
    ylab("fraction of cells")
}

source_list <- list()

## Exclude fibroids from analysis
subset_cell<-subset(x = s_obj, subset = condition_control != "Fibroid_control")

subset_cell$condition_control[subset_cell$condition_control=="Pristine_control"]="Healthy Control"
subset_cell$condition_full[subset_cell$condition_full=="Pristine_control"]="Healthy Control"


pdf(paste0(dir_out,"bar_Condition_full_nf.pdf"),height =8, width = 8)
p=(make_meta_barplot(subset_cell, condition_full, annotation_updated, dittoColors())+
     scale_fill_manual(values=dittoColors()[c(3,11,4)])+
     ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                         axis.text=element_text(size=15),))
print(p)
dev.off()
source_list[["Condition_full"]] <- p$data %>%
  mutate(
    condition_full = recode(
      condition_full,
      "Pristine_control" = "Healthy controls",
    )
  )
pdf(paste0(dir_out,"bar_Condition_control_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, condition_control, annotation_updated, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(3,4)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Condition_control"]] <- p$data %>%
  mutate(
    condition_control = recode(
      condition_control,
      "Pristine_control" = "Healthy controls",
      "disease" = "Endometriosis"
    )
  )

pdf(paste0(dir_out,"bar_Phase_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, Phase_menstrual_reduced, annotation_updated, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(2,1)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Phase"]] <- p$data

pdf(paste0(dir_out,"bar_Library_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, LIBRARY, annotation_updated, dittoColors())+
  scale_fill_manual(values=dittoColors())+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Library"]] <- p$data

pdf(paste0(dir_out,"bar_patient_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, Patient_id, annotation_updated, dittoColors())+
  scale_fill_manual(values=dittoColors())+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Patient"]] <- p$data


source_list <- lapply(source_list, function(x) x %>%
                        mutate(across(where(is.factor), as.character)) %>%
                        count(cluster, across(-cluster)) %>%
                        group_by(cluster) %>% mutate(fraction = n / sum(n)) %>% ungroup())
writexl::write_xlsx(source_list, path = paste0(source_data_out, "SFig11B-F.xlsx"))
