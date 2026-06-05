.libPaths("~/R/methylation/")
.libPaths()

library(dplyr)
library(ggplot2)

dir_in ="~/methylGSA2/"
dir_out ="~/methylGSA2/plot/"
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

plots_list = list()
for (i in 1:length(results_IRA)) {
  phase=unique(results_IRA[[i]]$CP)
  print(phase)
  plot_gsea<- ggplot(results_IRA[[i]], aes(x= NES, y=reorder(Description,NES), size=Size, 
                                           color=padj,label=NA)) + 
    geom_point(alpha = 0.8)+
    scale_color_gradient(low="red", high="blue") + 
    geom_text(size=15) + labs(y="Description")+ 
    theme_bw() +
    theme(axis.text = element_text(size = 16),
          axis.text.x = element_text(size=18,angle = 45, vjust = 0.5, hjust=.5)) +
    ggtitle(phase) 
  plots_list[[phase]]=plot_gsea
  
}


### We want to highligt specific sides
pdf(paste0(dir_out,"All_methylation_GSEA.pdf"),height = 4, width = 10)
plots_list[["All"]] + 
  scale_y_discrete(labels=c("negative regulation of extrinsic apoptotic signaling pathway"  = expression(bold("negative regulation of extrinsic apoptotic signaling pathway")),
                            "steroid hormone receptor signaling pathway"  = expression(bold("steroid hormone receptor signaling pathway" )),
                            "negative regulation of lymphocyte activation" = expression(bold("negative regulation of lymphocyte activation")),
                            "negative regulation of leukocyte activation"     = expression(bold("negative regulation of leukocyte activation")),
                            parse=TRUE))
dev.off()

pdf(paste0(dir_out,"PE_methylation_GSEA.pdf"),height = 4, width = 10)
plots_list[["PE"]] + 
  scale_y_discrete(labels=c("regulation of alpha-beta T cell activation"  = expression(bold("regulation of alpha-beta T cell activationy")),
                            "Notch signaling pathway"  = expression(bold("Notch signaling pathway" )),
                            parse=TRUE))
dev.off()


pdf(paste0(dir_out,"ESE_methylation_GSEA.pdf"),height = 4, width = 10)
plots_list[["ESE"]] + 
  scale_y_discrete(labels=c("regulation of epithelial cell differentiation"= expression(bold("regulation of epithelial cell differentiation")), 
                            parse=TRUE))
dev.off()


pdf(paste0(dir_out,"LSE_methylation_GSEA.pdf"),height = 4, width = 10)
plots_list[["LSE"]] + 
  scale_y_discrete(labels=c("negative regulation of leukocyte differentiation"  = expression(bold("negative regulation of leukocyte differentiation")),
                            "cadherin binding"  = expression(bold("cadherin binding" )),
                            "regulation of extrinsic apoptotic signaling pathway" = expression(bold("regulation of extrinsic apoptotic signaling pathway")),
                            "regulation of myeloid leukocyte differentiation"     = expression(bold("regulation of myeloid leukocyte differentiation")),
                            "regulation of response to wounding"  = expression(bold("regulation of response to wounding")),
                            "cell adhesion molecule binding"  = expression(bold("cell adhesion molecule binding")),
                            parse=TRUE))
dev.off()


pdf(paste0(dir_out,"MSE_methylation_GSEA.pdf"),height = 4, width = 10)
plots_list[["MSE"]] + 
  scale_y_discrete(labels=c("epithelial cell development"   = expression(bold("epithelial cell development" )),
                            parse=TRUE))
dev.off()


