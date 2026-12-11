.libPaths("/c4/home/almonteloya/R/decoupleR_tf/")
library(ggplot2)
library(dplyr)
library(ggrepel)
library(openxlsx)

dir_fibroid <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/fibroid_endometriosis/"
dir_healthy <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/broad/"
out_dir     <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/SFBroadVen/"
source_data_out <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"

# Flip sign for any comparison stored as CTL vs disease
flip_fibroid <- TRUE
flip_healthy <- FALSE

lab_a <- "OPP/Endometriosis"
lab_b <- "Healthy CTL/Endometriosis"

phases <- c("proliferative", "secretory")

# Cell-type display names (unmapped: underscores -> spaces)
ct_names <- c(
  Endothelia    = "Vascular Endothelia",
  Smooth_muscle = "Perivascular"
)
pretty_ct <- function(ct) ifelse(ct %in% names(ct_names), ct_names[ct], gsub("_", " ", ct))

# File name -> cell-type key
get_key <- function(f, phase) sub(paste0("_?", phase, "_DEG\\.RDS$"), "", basename(f))

# Load full DE tables for one phase, flipping sign if needed
load_df <- function(dir, phase, flip = FALSE){
  f <- list.files(dir, pattern = paste0("(_|/)?", phase, "_DEG\\.RDS$"), full.names = TRUE)
  setNames(lapply(f, function(x){
    df <- readRDS(x)
    if (flip) df$avg_log2FC <- -df$avg_log2FC
    df
  }), get_key(f, phase))
}

sig_flag <- function(fc, p) abs(fc) > 0.25 & p < 0.05

only_a <- paste(lab_a, "only")
only_b <- paste(lab_b, "only")
cols <- setNames(c("grey85", "purple3", "darkgreen", "firebrick"),
                 c("NS", only_a, only_b, "Both"))

source_list <- list()

for (phase in phases) {
  df_fibroid <- load_df(dir_fibroid, phase, flip = flip_fibroid)
  df_healthy <- load_df(dir_healthy, phase, flip = flip_healthy)
  
  common <- intersect(names(df_fibroid), names(df_healthy))
  message("[", phase, "] Matched: ",      paste(common, collapse = ", "))
  message("[", phase, "] Only fibroid: ", paste(setdiff(names(df_fibroid), common), collapse = ", "))
  message("[", phase, "] Only healthy: ", paste(setdiff(names(df_healthy), common), collapse = ", "))
  
  pdf(file.path(out_dir, paste0("loglog_broad_", phase, "_endo_vs_pristine.pdf")),
      width = 5, height = 5.5)
  for (ct in common) {
    a <- df_fibroid[[ct]];  b <- df_healthy[[ct]]
    g <- intersect(rownames(a), rownames(b))
    d <- data.frame(
      gene = g,
      fc_a = a[g, "avg_log2FC"], p_a = a[g, "p_val_adj"],
      fc_b = b[g, "avg_log2FC"], p_b = b[g, "p_val_adj"]
    ) %>%
      mutate(sa = sig_flag(fc_a, p_a), sb = sig_flag(fc_b, p_b),
             cat = case_when(sa & sb ~ "Both",
                             sa      ~ only_a,
                             sb      ~ only_b,
                             TRUE    ~ "NS"),
             cat = factor(cat, names(cols))) %>%
      arrange(cat)
    
    n_cat <- table(d$cat)
    leg_labels <- setNames(sprintf("%s (n = %d)", names(cols), as.integer(n_cat[names(cols)])),
                           names(cols))
    
    r <- cor(d$fc_a, d$fc_b, method = "spearman")
    lab <- d %>% filter(cat == "Both") %>%
      slice_max(abs(fc_a) + abs(fc_b), n = 15)
    
    p <- ggplot(d, aes(fc_a, fc_b, color = cat)) +
      geom_hline(yintercept = 0, linewidth = 0.3, color = "grey60") +
      geom_vline(xintercept = 0, linewidth = 0.3, color = "grey60") +
      geom_abline(slope = 1, linetype = "dashed", linewidth = 0.3, color = "grey40") +
      geom_point(size = 0.8, alpha = 0.7) +
      geom_text_repel(data = lab, aes(label = gene), size = 2.5,
                      color = "black", max.overlaps = Inf, segment.size = 0.2) +
      scale_color_manual(values = cols, labels = leg_labels, drop = FALSE) +
      guides(color = guide_legend(ncol = 2, override.aes = list(size = 2, alpha = 1))) +
      labs(title = paste0(pretty_ct(ct), " — ", phase),
           subtitle = sprintf("Spearman rho = %.2f (n = %d genes)", r, nrow(d)),
           x = paste("log2FC", lab_a), y = paste("log2FC", lab_b), color = NULL) +
      theme_classic(base_size = 10) +
      theme(legend.position = "bottom")
    print(p)
    
    # Source data: one sheet per cell type x phase (Excel sheet names max 31 chars)
    sheet <- substr(paste(pretty_ct(ct), phase), 1, 31)
    source_list[[sheet]] <- p$data %>%
      dplyr::select(gene, fc_a, p_a, fc_b, p_b, cat) %>%
      dplyr::rename(!!paste("log2FC", lab_a)    := fc_a,
                    !!paste("p_val_adj", lab_a) := p_a,
                    !!paste("log2FC", lab_b)    := fc_b,
                    !!paste("p_val_adj", lab_b) := p_b,
                    category = cat)
  }
  dev.off()
}

wb <- createWorkbook()
for (s in names(source_list)) {
  addWorksheet(wb, s)
  writeData(wb, s, .libPaths("/c4/home/almonteloya/R/decoupleR_tf/")
            library(ggplot2)
            library(dplyr)
            library(ggrepel)
            library(openxlsx)
            
            dir_fibroid <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/fibroid_endometriosis/"
            dir_healthy <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/broad/"
            out_dir     <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/SFBroadVen/"
            source_data_out <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"
            
            # Flip sign for any comparison stored as CTL vs disease
            flip_fibroid <- TRUE
            flip_healthy <- FALSE
            
            lab_a <- "OPP/Endometriosis"
            lab_b <- "Healthy CTL/Endometriosis"
            
            phases <- c("proliferative", "secretory")
            
            # Cell-type display names (unmapped: underscores -> spaces)
            ct_names <- c(
              Endothelia    = "Vascular Endothelia",
              Smooth_muscle = "Perivascular"
            )
            pretty_ct <- function(ct) ifelse(ct %in% names(ct_names), ct_names[ct], gsub("_", " ", ct))
            
            # File name -> cell-type key
            get_key <- function(f, phase) sub(paste0("_?", phase, "_DEG\\.RDS$"), "", basename(f))
            
            # Load full DE tables for one phase, flipping sign if needed
            load_df <- function(dir, phase, flip = FALSE){
              f <- list.files(dir, pattern = paste0("(_|/)?", phase, "_DEG\\.RDS$"), full.names = TRUE)
              setNames(lapply(f, function(x){
                df <- readRDS(x)
                if (flip) df$avg_log2FC <- -df$avg_log2FC
                df
              }), get_key(f, phase))
            }
            
            sig_flag <- function(fc, p) abs(fc) > 0.25 & p < 0.05
            
            only_a <- paste(lab_a, "only")
            only_b <- paste(lab_b, "only")
            cols <- setNames(c("grey85", "purple3", "darkgreen", "firebrick"),
                             c("NS", only_a, only_b, "Both"))
            
            source_list <- list()
            
            for (phase in phases) {
              df_fibroid <- load_df(dir_fibroid, phase, flip = flip_fibroid)
              df_healthy <- load_df(dir_healthy, phase, flip = flip_healthy)
              
              common <- intersect(names(df_fibroid), names(df_healthy))
              message("[", phase, "] Matched: ",      paste(common, collapse = ", "))
              message("[", phase, "] Only fibroid: ", paste(setdiff(names(df_fibroid), common), collapse = ", "))
              message("[", phase, "] Only healthy: ", paste(setdiff(names(df_healthy), common), collapse = ", "))
              
              pdf(file.path(out_dir, paste0("loglog_broad_", phase, "_endo_vs_pristine.pdf")),
                  width = 5, height = 5.5)
              for (ct in common) {
                a <- df_fibroid[[ct]];  b <- df_healthy[[ct]]
                g <- intersect(rownames(a), rownames(b))
                d <- data.frame(
                  gene = g,
                  fc_a = a[g, "avg_log2FC"], p_a = a[g, "p_val_adj"],
                  fc_b = b[g, "avg_log2FC"], p_b = b[g, "p_val_adj"]
                ) %>%
                  mutate(sa = sig_flag(fc_a, p_a), sb = sig_flag(fc_b, p_b),
                         cat = case_when(sa & sb ~ "Both",
                                         sa      ~ only_a,
                                         sb      ~ only_b,
                                         TRUE    ~ "NS"),
                         cat = factor(cat, names(cols))) %>%
                  arrange(cat)
                
                n_cat <- table(d$cat)
                leg_labels <- setNames(sprintf("%s (n = %d)", names(cols), as.integer(n_cat[names(cols)])),
                                       names(cols))
                
                r <- cor(d$fc_a, d$fc_b, method = "spearman")
                lab <- d %>% filter(cat == "Both") %>%
                  slice_max(abs(fc_a) + abs(fc_b), n = 15)
                
                p <- ggplot(d, aes(fc_a, fc_b, color = cat)) +
                  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey60") +
                  geom_vline(xintercept = 0, linewidth = 0.3, color = "grey60") +
                  geom_abline(slope = 1, linetype = "dashed", linewidth = 0.3, color = "grey40") +
                  geom_point(size = 0.8, alpha = 0.7) +
                  geom_text_repel(data = lab, aes(label = gene), size = 2.5,
                                  color = "black", max.overlaps = Inf, segment.size = 0.2) +
                  scale_color_manual(values = cols, labels = leg_labels, drop = FALSE) +
                  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2, alpha = 1))) +
                  labs(title = paste0(pretty_ct(ct), " — ", phase),
                       subtitle = sprintf("Spearman rho = %.2f (n = %d genes)", r, nrow(d)),
                       x = paste("log2FC", lab_a), y = paste("log2FC", lab_b), color = NULL) +
                  theme_classic(base_size = 10) +
                  theme(legend.position = "bottom")
                print(p)
                
                # Source data: one sheet per cell type x phase (Excel sheet names max 31 chars)
                sheet <- substr(paste(pretty_ct(ct), phase), 1, 31)
                source_list[[sheet]] <- p$data %>%
                  dplyr::select(gene, fc_a, p_a, fc_b, p_b, cat) %>%
                  dplyr::rename(!!paste("log2FC", lab_a)    := fc_a,
                                !!paste("p_val_adj", lab_a) := p_a,
                                !!paste("log2FC", lab_b)    := fc_b,
                                !!paste("p_val_adj", lab_b) := p_b,
                                category = cat)
              }
              dev.off()
            }
            
            wb <- createWorkbook()
            for (s in names(source_list)) {
              addWorksheet(wb, s)
              writeData(wb, s, source_list[[s]] %>% mutate(category = as.character(category)))
            }
            saveWorkbook(wb, paste0(source_data_out, "SFig7.xlsx"), overwrite = TRUE).libPaths("/c4/home/almonteloya/R/decoupleR_tf/")
library(ggplot2)
library(dplyr)
library(ggrepel)
library(openxlsx)

dir_fibroid <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/fibroid_endometriosis/"
dir_healthy <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/broad/"
out_dir     <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/SFBroadVen/"
source_data_out <- "/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/Source_Data/"

# Flip sign for any comparison stored as CTL vs disease
flip_fibroid <- TRUE
flip_healthy <- FALSE

lab_a <- "OPP/Endometriosis"
lab_b <- "Healthy CTL/Endometriosis"

phases <- c("proliferative", "secretory")

# Cell-type display names (unmapped: underscores -> spaces)
ct_names <- c(
  Endothelia    = "Vascular Endothelia",
  Smooth_muscle = "Perivascular"
)
pretty_ct <- function(ct) ifelse(ct %in% names(ct_names), ct_names[ct], gsub("_", " ", ct))

# File name -> cell-type key
get_key <- function(f, phase) sub(paste0("_?", phase, "_DEG\\.RDS$"), "", basename(f))

# Load full DE tables for one phase, flipping sign if needed
load_df <- function(dir, phase, flip = FALSE){
  f <- list.files(dir, pattern = paste0("(_|/)?", phase, "_DEG\\.RDS$"), full.names = TRUE)
  setNames(lapply(f, function(x){
    df <- readRDS(x)
    if (flip) df$avg_log2FC <- -df$avg_log2FC
    df
  }), get_key(f, phase))
}

sig_flag <- function(fc, p) abs(fc) > 0.25 & p < 0.05

only_a <- paste(lab_a, "only")
only_b <- paste(lab_b, "only")
cols <- setNames(c("grey85", "purple3", "darkgreen", "firebrick"),
                 c("NS", only_a, only_b, "Both"))

source_list <- list()

for (phase in phases) {
  df_fibroid <- load_df(dir_fibroid, phase, flip = flip_fibroid)
  df_healthy <- load_df(dir_healthy, phase, flip = flip_healthy)

  common <- intersect(names(df_fibroid), names(df_healthy))
  message("[", phase, "] Matched: ",      paste(common, collapse = ", "))
  message("[", phase, "] Only fibroid: ", paste(setdiff(names(df_fibroid), common), collapse = ", "))
  message("[", phase, "] Only healthy: ", paste(setdiff(names(df_healthy), common), collapse = ", "))

  pdf(file.path(out_dir, paste0("loglog_broad_", phase, "_endo_vs_pristine.pdf")),
      width = 5, height = 5.5)
  for (ct in common) {
    a <- df_fibroid[[ct]];  b <- df_healthy[[ct]]
    g <- intersect(rownames(a), rownames(b))
    d <- data.frame(
      gene = g,
      fc_a = a[g, "avg_log2FC"], p_a = a[g, "p_val_adj"],
      fc_b = b[g, "avg_log2FC"], p_b = b[g, "p_val_adj"]
    ) %>%
      mutate(sa = sig_flag(fc_a, p_a), sb = sig_flag(fc_b, p_b),
             cat = case_when(sa & sb ~ "Both",
                             sa      ~ only_a,
                             sb      ~ only_b,
                             TRUE    ~ "NS"),
             cat = factor(cat, names(cols))) %>%
      arrange(cat)

    n_cat <- table(d$cat)
    leg_labels <- setNames(sprintf("%s (n = %d)", names(cols), as.integer(n_cat[names(cols)])),
                           names(cols))

    r <- cor(d$fc_a, d$fc_b, method = "spearman")
    lab <- d %>% filter(cat == "Both") %>%
      slice_max(abs(fc_a) + abs(fc_b), n = 15)

    p <- ggplot(d, aes(fc_a, fc_b, color = cat)) +
      geom_hline(yintercept = 0, linewidth = 0.3, color = "grey60") +
      geom_vline(xintercept = 0, linewidth = 0.3, color = "grey60") +
      geom_abline(slope = 1, linetype = "dashed", linewidth = 0.3, color = "grey40") +
      geom_point(size = 0.8, alpha = 0.7) +
      geom_text_repel(data = lab, aes(label = gene), size = 2.5,
                      color = "black", max.overlaps = Inf, segment.size = 0.2) +
      scale_color_manual(values = cols, labels = leg_labels, drop = FALSE) +
      guides(color = guide_legend(ncol = 2, override.aes = list(size = 2, alpha = 1))) +
      labs(title = paste0(pretty_ct(ct), " — ", phase),
           subtitle = sprintf("Spearman rho = %.2f (n = %d genes)", r, nrow(d)),
           x = paste("log2FC", lab_a), y = paste("log2FC", lab_b), color = NULL) +
      theme_classic(base_size = 10) +
      theme(legend.position = "bottom")
    print(p)

    # Source data: one sheet per cell type x phase (Excel sheet names max 31 chars)
    sheet <- substr(paste(pretty_ct(ct), phase), 1, 31)
    source_list[[sheet]] <- p$data %>%
      dplyr::select(gene, fc_a, p_a, fc_b, p_b, cat) %>%
      dplyr::rename(!!paste("log2FC", lab_a)    := fc_a,
                    !!paste("p_val_adj", lab_a) := p_a,
                    !!paste("log2FC", lab_b)    := fc_b,
                    !!paste("p_val_adj", lab_b) := p_b,
                    category = cat)
  }
  dev.off()
}

source_list <- lapply(source_list, function(x) x %>% mutate(category = as.character(category)))
writexl::write_xlsx(source_list, path = paste0(source_data_out, "SFig7.xlsx"))
