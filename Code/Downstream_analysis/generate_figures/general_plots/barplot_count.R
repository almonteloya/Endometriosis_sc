## Barplots of the number of up- and downregulated DEGs per cell type
## (pristine vs disease, secretory and proliferative phases)
## Labels come from the file names: "dStromal_early_..._DEG.RDS" -> "dStromal early"

library(dplyr)
library(ggplot2)

base_dir <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025"
deg_dir  <- file.path(base_dir, "DEG/pristine_disease")
source_dir <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"

## ---- Labels ---------------------------------------------------------------
to_key  <- function(x) sub("(_(secretory|proliferative))?_DEG\\.RDS$", "", x)
relabel <- function(x) gsub("_", " ", to_key(x))

## ---- Count DEGs per cell type ---------------------------------------------
count_degs <- function(dir, padj = 0.05, lfc = 0.25) {
  files   <- list.files(dir, pattern = "RDS", full.names = TRUE)
  markers <- setNames(lapply(files, readRDS), basename(files))
  
  data.frame(
    celltype      = names(markers),
    Upregulated   = vapply(markers, function(m) sum(m$p_val_adj < padj & m$avg_log2FC >  lfc), integer(1)),
    Downregulated = vapply(markers, function(m) sum(m$p_val_adj < padj & m$avg_log2FC < -lfc), integer(1)),
    row.names = NULL
  )
}

## ---- Plot -----------------------------------------------------------------
## reverse = TRUE draws bars leftwards (proliferative), mirroring secretory.
## celltype_order = cell type keys (file name without suffix), bottom to top.
plot_degs <- function(counts, out_file, ymax, reverse = FALSE,
                      keep = NULL, celltype_order = NULL) {
  df <- reshape2::melt(counts, id.vars = "celltype",
                       measure.vars = c("Upregulated", "Downregulated"))
  if (!is.null(keep)) df <- df[df$celltype %in% keep, ]
  
  lv <- sort(unique(df$celltype))
  if (!is.null(celltype_order)) lv <- lv[order(match(to_key(lv), celltype_order))]
  df$celltype <- factor(df$celltype, levels = lv)
  
  y_scale <- if (reverse) scale_y_reverse(limits = c(ymax, 0)) else
    scale_y_continuous(limits = c(0, ymax))
  
  p <- ggplot(df, aes(x = celltype, y = value, fill = variable)) +
    geom_col() +
    scale_fill_manual(values = c(Upregulated = "red", Downregulated = "blue")) +
    y_scale +
    scale_x_discrete(position = "top", labels = relabel) +
    coord_flip() +
    theme_minimal() +
    theme(text = element_text(size = 20), legend.position = "bottom")
  
  ggsave(out_file, p, height = 4, width = 8)
}

## ---- Stromal (Fig 3) ------------------------------------------------------
# Bottom to top
stromal_order <- c("eStromal", "eStromal_Cycling", "Pericyte",
                   "dStromal_early", "eStromal_MMPs", "dStromal_late",
                   "dStromal_mid")

sec <- count_degs(file.path(deg_dir, "stromal_specific/secretory"))
pro <- count_degs(file.path(deg_dir, "stromal_specific/proliferative"))

plot_degs(sec, file.path(base_dir, "Fig3/barplot_secretory_stromal.pdf"),
          ymax = 150, celltype_order = stromal_order)
plot_degs(pro, file.path(base_dir, "Fig3/barplot_proliferative_stromal.pdf"),
          ymax = 150, celltype_order = stromal_order, reverse = TRUE)

###--- Save
write.csv(sec, file = paste0(source_dir, "Fig3G_1.csv"), row.names = FALSE, quote = FALSE)
write.csv(pro, file = paste0(source_dir, "Fig3G_2.csv"), row.names = FALSE, quote = FALSE)

## ---- Epithelial (Fig 4) ---------------------------------------------------
epi_cells <- c("Glandular", "Glandular_ECM_high", "Ciliated")

sec <- count_degs(file.path(deg_dir, "epithelial_specific/secretory"))
pro <- count_degs(file.path(deg_dir, "epithelial_specific/proliferative"))

plot_degs(sec, file.path(base_dir, "Fig4/barplot_secretory_epi.pdf"),
          ymax = 900, keep = paste0(epi_cells, "_secretory_DEG.RDS"))
plot_degs(pro, file.path(base_dir, "Fig4/barplot_proliferative_epi.pdf"),
          ymax = 900, keep = paste0(epi_cells, "_proliferative_DEG.RDS"), reverse = TRUE)

###--- Save
write.csv(sec, file = paste0(source_dir, "Fig4F_1.csv"), row.names = FALSE, quote = FALSE)
write.csv(pro, file = paste0(source_dir, "Fig4F_2.csv"), row.names = FALSE, quote = FALSE)


## ---- Immune (Fig 5) -------------------------------------------------------
immune_cells <- c("CD8+_T_cells", "Monocytes", "NK_cells", "MAST", "Macrophages")

sec <- count_degs(file.path(deg_dir, "immune_broad/secretory"))
pro <- count_degs(file.path(deg_dir, "immune_broad/proliferative"))

# No MAST DEG file in secretory: add an empty row so both panels match
sec <- rbind(sec, data.frame(celltype = "MAST_secretory_DEG.RDS",
                             Upregulated = 0L, Downregulated = 0L))

plot_degs(sec, file.path(base_dir, "Fig5/barplot_secretory_immune.pdf"),
          ymax = 120, keep = paste0(immune_cells, "_secretory_DEG.RDS"))
plot_degs(pro, file.path(base_dir, "Fig5/barplot_proliferative_immune.pdf"),
          ymax = 120, keep = paste0(immune_cells, "_proliferative_DEG.RDS"), reverse = TRUE)

###--- Save
write.csv(sec, file = paste0(source_dir, "Fig5C_1.csv"), row.names = FALSE, quote = FALSE)
write.csv(pro, file = paste0(source_dir, "Fig5C_2.csv"), row.names = FALSE, quote = FALSE)
