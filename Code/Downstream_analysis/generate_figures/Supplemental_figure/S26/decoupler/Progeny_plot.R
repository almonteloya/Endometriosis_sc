library("dplyr")
library("ggplot2")
dir_in="~/seurat_objects/"
dir_out="~/progenic/"

## read data
obj_s_meta = readRDS(paste0(dir_in,"metadata_merged_all.RDS"))
acts = readRDS(paste0(dir_out,"Pro_merged_data_celltype_all_2025.RDS"))


## We need to change some names in metadata
condition_control_modified=as.factor((obj_s_meta$condition_control))
levels(condition_control_modified)= c("disease","Fibroid" ,"Control")
obj_s_meta$condition_control = condition_control_modified

## Celltype
labels_new=as.factor((obj_s_meta$labels_singleR_reduced))
levels(labels_new)= c("Immune","Stromal_fibroblast" ,"Unciliated_Epithelia",
                      "Endothelia", "Perivascular","Ciliated_Epithelia")
obj_s_meta$labels_new = labels_new


## Select some rows from metadata
meta_select=(obj_s_meta %>% 
               select(labels_new,condition_control,Phase_menstrual_reduced)) %>% 
  tibble::rownames_to_column("condition")

### Merge and filter
merged_df <- acts %>%
  left_join(meta_select, by = "condition") %>% 
  filter(condition_control!="Fibroid") %>%
  select(-condition,-statistic)


### Calculate difference in score

## Filter by pvalue

merged_df=merged_df %>% 
  filter(p_value<0.05)

## Get the average score per cell group
avg_scores <- merged_df %>%
  group_by(labels_new,condition_control,Phase_menstrual_reduced,source) %>%
  summarise(mean_score = mean(score, na.rm = TRUE)) %>%
  ungroup()



get_delta = function(MS,CT){
  ## Subset by menstrual phase and condition
  ## Calculate differece endo - control
  ## Return df 
  subset_cell = avg_scores  %>% filter(Phase_menstrual_reduced==MS &
                                         labels_new==CT)  %>%
    select(-Phase_menstrual_reduced,-labels_new)  %>% as.data.frame
  
  
  df_lfc <- subset_cell %>%
    tidyr::pivot_wider(names_from = condition_control, values_from = mean_score)
  df_lfc <- df_lfc %>%
    mutate(delta = disease - Control) %>%
    select(source,delta) %>% mutate(menstrual_phase= MS,
                                    celltype=CT)
  df_lfc
}

celltypes = unique(merged_df$labels_new)
Phases = unique(merged_df$Phase_menstrual_reduced)

results_delta <- list()

for (i in celltypes) {
  for (j in Phases) {
    name <- paste(i, j, sep = "_")
    results_delta[[name]] <- get_delta(j, i)
  }
}

combined_results <- do.call(rbind, results_delta)


####----- Plot
s_factor <- factor(
  combined_results$source,
  levels = c("WNT",  "Trail", "TGFb", "JAK-STAT",
             "TNFa", "Estrogen", "VEGF",
             "p53", "Androgen","EGFR", "PI3K","MAPK", "NFkB","Hypoxia" )
)

combined_results$s_factor=s_factor


bplot <- ggplot(combined_results, aes(
  x = menstrual_phase, 
  y = s_factor, 
  color = delta,
  size = 3
)) +
  geom_point() +
  scale_color_gradient2(low = "darkblue", mid = "white", high = "red", midpoint = 0) +
  theme_minimal() +
  facet_grid(. ~ celltype, scales = "fixed") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(size = 12)   # Increase facet text size
  )



pdf(paste0(dir_out,"Progenic_results.pdf"),
    width = 11,height = 5)
bplot
dev.off()

source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/Supplemental/"
write.csv(combined_results %>% 
            select(menstrual_phase,s_factor,delta),
          file = paste0(source_data_out, "SFig26A.csv"),
          row.names = FALSE,quote = F)
