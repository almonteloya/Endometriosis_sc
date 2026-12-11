## cluster compostion
## Broad celltypes

library(ggplot2)
library(Seurat)
library(dittoSeq)
library(dplyr)

dir_in='/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/seurat_objects/'
dir_out<- '/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Sfig1/'
source_data_out <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"
dir.create(dir_out)


make_meta_barplot = function(sobj, feature, cluster, col_vec){
  sobj %>%
    dplyr::select({{feature}}, {{cluster}}) %>% na.omit() %>%
    dplyr::rename(cluster={{cluster}}) %>%
    ggplot(aes(x=cluster, fill={{feature}}))+
    geom_bar(position="fill")+
    theme_bw()+
    scale_fill_manual(values=dittoColors(length(unique(sobj %>% pull({{feature}})))))+
    theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.2),
          axis.title.x=element_blank())+
    ylab("fraction of cells")
}
plot_comp<-function(){
  pdf(paste0(dir_out,"bar_patient.pdf"),height =8, width = 8)
  make_meta_barplot(s_obj, Patient_id, labels_singleR_reduced, dittoColors())+
    scale_fill_manual(values=dittoColors())+
    ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                        axis.text=element_text(size=15),)
  dev.off()
  
  pdf(paste0(dir_out,"bar_Condition.pdf"),height =8, width = 8)
  make_meta_barplot(s_obj, Condition, labels_singleR_reduced, dittoColors())+
    scale_fill_manual(values=dittoColors()[c(7,3)])+
    ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                        axis.text=element_text(size=15),)
  dev.off()
  
  pdf(paste0(dir_out,"bar_Condition_full.pdf"),height =8, width = 8)
  make_meta_barplot(s_obj, condition_full, labels_singleR_reduced, dittoColors())+
    scale_fill_manual(values=dittoColors()[c(3,11,7,4)])+
    ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                        axis.text=element_text(size=15),)
  dev.off()
  
  pdf(paste0(dir_out,"bar_Condition_control.pdf"),height =8, width = 8)
  make_meta_barplot(s_obj, condition_control, labels_singleR_reduced, dittoColors())+
    scale_fill_manual(values=dittoColors()[c(3,7,4)])+
    ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                        axis.text=element_text(size=15),)
  dev.off()
  
  pdf(paste0(dir_out,"bar_Phase.pdf"),height =8, width = 8)
  make_meta_barplot(s_obj, Phase_menstrual_reduced, labels_singleR_reduced, dittoColors())+
    scale_fill_manual(values=dittoColors()[c(2,1)])+
    ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                        axis.text=element_text(size=15),)
  dev.off()
  
  pdf(paste0(dir_out,"bar_Library.pdf"),height =8, width = 8)
  make_meta_barplot(s_obj, LIBRARY, labels_singleR_reduced, dittoColors())+
    scale_fill_manual(values=dittoColors())+
    ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                        axis.text=element_text(size=15),)
  dev.off()
  
}



s_ob_meta = readRDS(file=paste0(dir_in,"metadata_merged_all_2026.RDS"))
### Now cluster compostions

## Exclude fibroids from analysis
#s_ob_meta <- s_ob_meta[s_ob_meta$condition_control != "Fibroid_control",]


s_ob_meta$condition_control[s_ob_meta$condition_control=="Pristine_control"]="Healthy Control"
s_ob_meta$condition_control[s_ob_meta$condition_control=="Fibroid_control"]="OPP controls"

s_ob_meta$condition_full[s_ob_meta$condition_full=="Pristine_control"]="Healthy Control"
s_ob_meta$condition_full[s_ob_meta$condition_full=="Pathological_control"]="OPP controls"

s_ob_meta$condition_full=factor(s_ob_meta$condition_full,levels=c("I-II", "III-IV","OPP controls","Healthy Control"))

source_list <- list()

pdf(paste0(dir_out,"bar_Condition_full_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(s_ob_meta, condition_full, broad_label1, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(3,11,7,4)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Condition_full"]] <- p$data

pdf(paste0(dir_out,"bar_Condition_control_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(s_ob_meta, condition_control, broad_label1, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(3,4,7)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Condition_control"]] <- p$data %>%
  mutate(condition_control = recode(condition_control, "disease" = "Endometriosis"))

pdf(paste0(dir_out,"bar_Phase_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(s_ob_meta, Phase_menstrual_reduced, broad_label1, dittoColors())+
  scale_fill_manual(values=dittoColors()[c(2,1)])+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Phase"]] <- p$data

pdf(paste0(dir_out,"bar_Library_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(s_ob_meta, LIBRARY, broad_label1, dittoColors())+
  scale_fill_manual(values=dittoColors())+
  ylab("fraction of cluster") + theme(legend.text = element_text(size=15),
                                      axis.text=element_text(size=15),)
print(p)
dev.off()
source_list[["Library"]] <- p$data

pdf(paste0(dir_out,"bar_patient_nf.pdf"),height =8, width = 8)
p=make_meta_barplot(s_ob_meta, Patient_id, broad_label1, dittoColors())+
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
writexl::write_xlsx(source_list, path = paste0(source_data_out, "SFig1C_F.xlsx"))
