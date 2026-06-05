.libPaths("~/R/methylation/")
.libPaths()

library(dplyr)
library(ggplot2)

dir_in ="/krummellab/data1/immunox/XREP1a/methylation/methylGSA2/"
dir_out ="/krummellab/data1/immunox/XREP1a/methylation/methylGSA2/plot/"
dir.create(dir_out)

filter_go <- function(GO_table,Phase) {
  GO_table %>% dplyr::select(Description,padj,NES,Size) %>% 
    dplyr::filter(padj<0.05) %>% arrange(padj)  %>%
    dplyr::slice_head(n = 10)   %>% mutate(CP=Phase)
}

## Results from methylIRA
results_go_files=list.files(dir_in,pattern="RDS", full.names=T)
results_go_names=c("All","PE","ESE","LSE","MSE","SE")

results_go_files
res_go=lapply(results_go_files, readRDS)

results_IRA=list()
for (i in 1:length(res_go)) {
  results_IRA[[i]]=filter_go(res_go[[i]],results_go_names[[i]])
}

results_IRA <- results_IRA[sapply(results_IRA, nrow) > 0]


### All of the GSEA results
results_IRA

labels_vec <- c(
  "negative regulation of extrinsic apoptotic signaling pathway",
  "steroid hormone receptor signaling pathway",
  "negative regulation of lymphocyte activation",
  "negative regulation of leukocyte activation",
  "regulation of alpha-beta T cell activation",
  "Notch signaling pathway",
  "regulation of epithelial cell differentiation",
  "negative regulation of leukocyte differentiation",
  "cadherin binding",
  "regulation of extrinsic apoptotic signaling pathway",
  "regulation of myeloid leukocyte differentiation",
  "regulation of response to wounding",
  "cell adhesion molecule binding",
  "epithelial cell development")

df_combined=do.call(rbind, results_IRA)

df_combined=df_combined %>% filter(Description %in% labels_vec)

df_combined$CP <- factor(df_combined$CP,
                         levels = c("All", "PE","ESE", "MSE", "LSE"))
df_combined$Description <- factor(
  df_combined$Description,
  levels = unique(df_combined$Description)
)

# Reverse order for plotting
df_combined$Description <- forcats::fct_rev(df_combined$Description)
#levels(df_combined$CP)=c("All cycle phases", "ESE", "MSE", "LSE", "PE")


df_combined <- df_combined[order(df_combined$CP), ]

df_combined$Description <- factor(
  df_combined$Description,
  levels = unique(df_combined$Description)
)


pdf(paste0(dir_out,"methylation_top_GSEA.pdf"),height = 6, width = 10)

pl=ggplot(df_combined, aes(x= CP, y=Description, size=NES, 
                             color=padj,label=NA)) + 
  geom_point(alpha = 0.8)+
  geom_text(size=15) + labs(y="Description")+ 
  theme_bw() + 
  scale_color_gradient(low="red", high="blue") + 
  theme(axis.text = element_text(size = 16),
        axis.text.x = element_text(size=18,angle = 90, vjust = 0.5, hjust=.5))+
  ggtitle("Selected Top Pathways")
print(pl)
dev.off()

