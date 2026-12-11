library(dplyr)
library(ggplot2)


#### Leukocyte migration in endothelia
## Using cellcha
dir_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/reviews/cellchat/"
dir_pristine="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/cellchat/"

###Secretory
CC_path_secretory<- readRDS(paste0(dir_pristine,"cellchat_mat_pathway_secretory.RDS"))
CC_LR_secretory <- readRDS(paste0(dir_pristine,"cellchat_mat_LR_secretory.RDS"))

##Proliferative
CC_path_proliferative<- readRDS(paste0(dir_pristine,"cellchat_mat_pathway_proliferative.RDS"))
CC_LR_proliferative<- readRDS(paste0(dir_pristine,"cellchat_mat_LR_proliferative.RDS"))

df_control=CC_path_secretory$control_sec
df_disease=CC_path_secretory$disease_secretory
### Endothelia secretory as target 
st_c<-  df_control %>% filter (source == "Endothelia") 
st_c$conditon<-"Control"
##Disease
st_d<-  df_disease%>% filter (source == "Endothelia") 
st_d$conditon<-"Disease"

d_s<- data.frame(rbind(st_c,st_d))

## top pathways
(d_s[order(-d_s$prob), ])



#Merging both dataframes by Target and Pathway
merged_df <- merge(st_d, st_c, by = c('target', 'pathway_name'), suffixes = c('_disease', '_control'), all = TRUE)


###

# Replace NA with 0 for the missinng pathwys
merged_df[is.na(merged_df)] <- 0

## Addding a pseudocount 
merged_df$prob_df1_pseudo<-merged_df$prob_disease + .000001
merged_df$prob_df2_pseudo<-merged_df$prob_control+ .000001

## Calculate logF change
merged_df$Probability_Log2_Ratio <- log2(merged_df$prob_df1_pseudo / merged_df$prob_df2_pseudo)

merged_df <- merged_df %>%
  mutate(target2 = recode(target,
                         "Smooth_muscle" = "Perivascular",
                         "Endothelia" = "V. Endothelia",
                         "Lymphatic" = "Lymphatic Endothelia"))

bplot_sec <- ggplot(merged_df, aes(x = target2, y = pathway_name, color =Probability_Log2_Ratio)) +
  geom_point(alpha = 0.7,size=4) +  # Adjust the transparency of the bubbles
  #scale_color_gradient(low = "lightblue", high = "red") +  # Gradient color from blue to red
  labs(x = "target", y = "Pathway Name", color = "Log2FC Prob") +  # Correct usage of labs for axis and legend titles
  theme_minimal() +  # Use a minimal theme
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),  # Rotate x-axis text
    axis.text.y = element_text(size = 10),  # Adjust y-axis text size
    plot.title = element_text(hjust = 0.5)) +
  scale_color_gradient2(low="blue", mid="white", high="red") +
  ggtitle("Endothelia as source -- Secretory phase")

bplot_sec

merged_df[order(-merged_df$Probability_Log2_Ratio), ][1:10,1:4]


source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/Supplemental/"
write.csv(merged_df %>% select(target2,pathway_name,Probability_Log2_Ratio),
          file = paste0(source_data_out, "SFig25B.csv"),
          row.names = FALSE,quote = F)

### prliferative


df_control=CC_path_proliferative$control_pro
df_disease=CC_path_proliferative$disease_proliferative
### Endothelia secretory as target 
st_c<-  df_control %>% filter (source == "Endothelia") 
st_c$conditon<-"Control"
##Disease
st_d<-  df_disease%>% filter (source == "Endothelia") 
st_d$conditon<-"Disease"

d_s<- data.frame(rbind(st_c,st_d))

## top pathways
(d_s[order(-d_s$prob), ])



#Merging both dataframes by Target and Pathway
merged_df <- merge(st_d, st_c, by = c('target', 'pathway_name'), suffixes = c('_disease', '_control'), all = TRUE)

# Replace NA with 0 for the missinng pathwys
merged_df[is.na(merged_df)] <- 0

## Addding a pseudocount 
merged_df$prob_df1_pseudo<-merged_df$prob_disease + .000001
merged_df$prob_df2_pseudo<-merged_df$prob_control+ .000001

## Calculate logF change
merged_df$Probability_Log2_Ratio <- log2(merged_df$prob_df1_pseudo / merged_df$prob_df2_pseudo)

merged_df <- merged_df %>%
  mutate(target2 = recode(target,
                          "Smooth_muscle" = "Perivascular",
                          "Endothelia" = "V. Endothelia",
                          "Lymphatic" = "Lymphatic Endothelia"))


bplot_pro <- ggplot(merged_df, aes(x = target2, y = pathway_name, color =Probability_Log2_Ratio)) +
  geom_point(alpha = 0.7,size=4) +  # Adjust the transparency of the bubbles
  #scale_color_gradient(low = "lightblue", high = "red") +  # Gradient color from blue to red
  labs(x = "target", y = "Pathway Name", color = "Log2FC Prob") +  # Correct usage of labs for axis and legend titles
  theme_minimal() +  # Use a minimal theme
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),  # Rotate x-axis text
    axis.text.y = element_text(size = 10),  # Adjust y-axis text size
    plot.title = element_text(hjust = 0.5)) +
  scale_color_gradient2(low="blue", mid="white", high="red") +
  ggtitle("Endothelia as source -- Proliferative phase")

bplot_pro

source_data_out="/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/Supplemental/"
write.csv(merged_df %>% select(target2,pathway_name,Probability_Log2_Ratio),
          file = paste0(source_data_out, "SFig25A.csv"),
          row.names = FALSE,quote = F)

merged_df[order(-merged_df$Probability_Log2_Ratio), ][1:10,1:10]

require(gridExtra)


pdf(paste0(dir_out,"Endothelia_source.pdf"),width = 10)
grid.arrange(bplot_pro, bplot_sec, ncol=2)
dev.off()
  