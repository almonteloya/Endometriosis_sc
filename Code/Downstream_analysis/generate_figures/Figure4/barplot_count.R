

### Generate two plots. one for each phase
library(dplyr)
library(tidyr)
library(reshape2)
library(ggplot2)


data_generate <- function(dir, phase) {
  
  ## Get the RDS files of the DEG
  files <- list.files(
    path = dir,
    pattern = "RDS",
    full.names = TRUE
  )
  
  filtered_markers <- lapply(files, readRDS)
  
  names_file <- list.files(
    path = dir,
    pattern = "RDS",
    full.names = FALSE
  )
  
  names(filtered_markers) <- names_file
  
  
  ## Count upregulated genes
  dim_cat_fil_pos <- function(f_markers) {
    nrow(
      f_markers %>%
        dplyr::filter(
          p_val_adj < 0.05 &
            abs(avg_log2FC) > 0.25 &
            avg_log2FC > 0
        )
    )
  }
  
  
  ## Count downregulated genes
  dim_cat_fil_neg <- function(f_markers) {
    nrow(
      f_markers %>%
        dplyr::filter(
          p_val_adj < 0.05 &
            abs(avg_log2FC) > 0.25 &
            avg_log2FC < 0
        )
    )
  }
  
  
  ## Apply filters
  DEG_num_log_pos <- unlist(
    sapply(filtered_markers, dim_cat_fil_pos)
  )
  
  DEG_num_log_neg <- unlist(
    sapply(filtered_markers, dim_cat_fil_neg)
  )
  
  
  ## Create table
  DEG_count <- data.frame(
    celltype = names_file,
    Upregulated = DEG_num_log_pos,
    Downregulated = DEG_num_log_neg
  )
  
  ## Add phase
  DEG_count$group <- phase
  
  return(DEG_count)
}



dir <- "~/DEG/pristine_disease/epithelial_specific/secretory/"

secretory_genes <- data_generate(
  dir,
  "secretory"
)


dir <- "~/DEG/pristine_disease/epithelial_specific/proliferative/"

proliferative_genes <- data_generate(
  dir,
  "proliferative"
)




melted_df_pro <- reshape2::melt(
  proliferative_genes,
  id.vars = "celltype",
  measure.vars = c("Upregulated", "Downregulated")
)

melted_df_sec <- reshape2::melt(
  secretory_genes,
  id.vars = "celltype",
  measure.vars = c("Upregulated", "Downregulated")
)



# ============================================================
# Remove phase-specific suffix from celltype
#
# Example:
# HSP-stromal-fibroblast_proliferative_DEG.RDS
#                       ↓
# HSP-stromal-fibroblast
#
# HSP-stromal-fibroblast_secretory_DEG.RDS
#                       ↓
# HSP-stromal-fibroblast
# ============================================================

melted_df_pro$celltype <- sub(
  "_proliferative_DEG\\.RDS$",
  "",
  melted_df_pro$celltype
)

melted_df_sec$celltype <- sub(
  "_secretory_DEG\\.RDS$",
  "",
  melted_df_sec$celltype
)



# ============================================================
# Get all cell types from BOTH datasets
# ============================================================

all_celltypes <- union(
  unique(melted_df_sec$celltype),
  unique(melted_df_pro$celltype)
)



# ============================================================
# Add missing cell types to each dataset
# Missing values are set to 0
# ============================================================

melted_df_sec <- melted_df_sec %>%
  tidyr::complete(
    celltype = all_celltypes,
    variable = c("Upregulated", "Downregulated"),
    fill = list(value = 0)
  )


melted_df_pro <- melted_df_pro %>%
  tidyr::complete(
    celltype = all_celltypes,
    variable = c("Upregulated", "Downregulated"),
    fill = list(value = 0)
  )



# ============================================================
# Define ONE common cell-type order
# ============================================================

#celltype_order <- c()


# If there are any additional cell types that were not
# explicitly included above, add them at the end

# celltype_order <- c(celltype_order, setdiff(all_celltypes, celltype_order))



# ============================================================
# Apply SAME order to both datasets
# ============================================================

#melted_df_sec$celltype <- factor(
#  melted_df_sec$celltype,
#  levels = celltype_order
#)

#melted_df_pro$celltype <- factor(
#  melted_df_pro$celltype,
#  levels = celltype_order)



# ============================================================
# Secretory plot
# ============================================================

pdf(
  "~/Fig3/barplot_secretory_epithelial.pdf",
  height = 4,
  width = 8
)

ggplot(
  melted_df_sec,
  aes(
    x = celltype,
    y = value,
    fill = variable
  )
) +
  geom_bar(
    stat = "identity"
  ) +
  scale_fill_manual(
    values = c(
      Upregulated = "red",
      Downregulated = "blue"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 150)
  ) +
  theme_minimal() +
  coord_flip() +
  scale_x_discrete(
    position = "top"
  ) +
  theme(
    text = element_text(size = 20),
    legend.position = "bottom"
  )

dev.off()



# ============================================================
# Proliferative plot
# ============================================================

pdf(
  "~/Fig3/barplot_proliferative_epithelial.pdf",
  height = 4,
  width = 8
)

ggplot(
  melted_df_pro,
  aes(
    x = celltype,
    y = value,
    fill = variable
  )
) +
  geom_bar(
    stat = "identity"
  ) +
  scale_fill_manual(
    values = c(
      Upregulated = "red",
      Downregulated = "blue"
    )
  ) +
  scale_y_reverse(
    limits = c(150, 0)
  ) +
  theme_minimal() +
  coord_flip() +
  scale_x_discrete(
    position = "top"
  ) +
  theme(
    text = element_text(size = 20),
    legend.position = "bottom"
  )

dev.off()

