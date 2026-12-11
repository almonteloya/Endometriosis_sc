library(ggplot2)
library(Seurat)
library(dittoSeq)
library(dplyr)

dir_in='/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/'
source_data_out <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"
s_obj = readRDS(file=paste0(dir_in,"Immune_obj_2026.RDS"))
s_obj@meta.data <- s_obj@meta.data %>% mutate(condition_control=recode(condition_full,
                                                                       "III-IV" ="disease",
                                                                       "I-II" ="disease",
                                                                       "Pathological_control"= "Pathological_control" ,
                                                                       "Pristine_control" = "Healthy control"))

s_obj@meta.data <- s_obj@meta.data %>% mutate(condition_full2=recode(condition_full,
                                                                     "III-IV" ="III-IV",
                                                                     "I-II" ="I-II",
                                                                     "Pathological_control"= "Pathological_control" ,
                                                                     "Pristine_control" = "Healthy control"))

subset_cell<-subset(x = s_obj, subset = condition_control != "Pathological_control")

dir_out<- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Sfig14/'
dir.create(dir_out)

##### Barplots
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

# cell-level p$data -> fraction of cluster per feature level
to_fraction <- function(source_list){
  lapply(source_list, function(x) x %>%
           mutate(across(where(is.factor), as.character)) %>%
           count(cluster, across(-cluster)) %>%
           group_by(cluster) %>% mutate(fraction = n / sum(n)) %>% ungroup())
}

source_list <- list()

pdf(paste0(dir_out,"bar_Condition_full_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, condition_full2, immune_agregate1_c, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(4,11,3)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Condition_full"]] <- p$data

pdf(paste0(dir_out,"bar_Condition_control_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, condition_control, immune_agregate1_c, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(3,4)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Condition_control"]] <- p$data %>%
  mutate(condition_control = recode(condition_control, "disease" = "Endometriosis"))

pdf(paste0(dir_out,"bar_Phase_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, Phase_menstrual_reduced, immune_agregate1_c, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(2,1)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Phase"]] <- p$data

pdf(paste0(dir_out,"bar_Library_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, LIBRARY, immune_agregate1_c, dittoColors())+
  scale_fill_manual(values=dittoColors())+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Library"]] <- p$data

pdf(paste0(dir_out,"bar_patient_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(subset_cell, Patient_id, immune_agregate1_c, dittoColors())+
  scale_fill_manual(values=dittoColors())+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Patient"]] <- p$data

writexl::write_xlsx(to_fraction(source_list), path = paste0(source_data_out, "SFig19A-E.xlsx"))

