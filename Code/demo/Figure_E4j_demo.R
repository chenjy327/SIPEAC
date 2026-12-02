suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(Seurat)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "Code/demo/Figure_E4j_demo.rds"
out_dir  <- if (length(args) >= 2) args[2] else "results/demo/Figure_E4j"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(rds_path)

mycolor_new <- c("#F7CCC1", "#BCD1EC", "#9688BF", "#A8DEE0")
mean_fun <- function(x) data.frame(y = max(x), label = round(mean(x), 3))

make_ifi30_boxplot <- function(df, x_col, y_col, title_txt) {
  ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_boxplot(aes(color = .data[[x_col]]), position = position_dodge(0.8),
                 width = 0.5, outlier.colour = "white") +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.15),
                shape = 21, size = 0.8, stroke = 0.8,
                aes(color = .data[[x_col]]), alpha = 0.65) +
    scale_color_manual(values = mycolor_new) +
    stat_summary(fun.data = mean_fun, geom = "text", size = 3, color = "black") +
    labs(title = title_txt, x = "", y = "IFI30 expression") +
    theme_classic(base_line_size = 0.5) +
    theme(
      plot.title = element_text(size = 10, color = "black", hjust = 0.5, face = "bold"),
      legend.position = "none",
      axis.text.x = element_text(size = 10, color = "black", face = "bold"),
      axis.text.y = element_text(size = 10, color = "black", face = "bold"),
      panel.border = element_rect(linetype = "solid", linewidth = 0.5, fill = NA)
    ) +
    stat_compare_means(comparisons = list(c("T", "P")),
                       method = "wilcox.test", label = "p.format", bracket.size = 0.3, size = 3)
}

hep <- subset(demo$HCC_annotated_with_Peri, annotation %in% c("Tumor_Hepatocyte"))
df_exp_sc <- FetchData(hep, vars = c("Loci", "orig.ident", "IFI30")) %>%
  setNames(c("Tissue", "samplename", "exp")) %>%
  group_by(samplename, Tissue) %>%
  summarise(mean_exp = mean(exp), .groups = "drop")

ggsave(
  file.path(out_dir, "boxplot_scRNA_hep.pdf"),
  make_ifi30_boxplot(df_exp_sc, "Tissue", "mean_exp", "scRNA-seq Hepatocytes"),
  width = 4, height = 4, device = cairo_pdf, bg = "white"
)
write.csv(df_exp_sc, file.path(out_dir, "scRNA_IFI30.csv"), row.names = FALSE)

ifi30_bulk <- data.frame(
  sample = colnames(demo$rpkm_1104),
  IFI30 = log2(as.numeric(demo$rpkm_1104["IFI30", ]) + 1)
) %>%
  left_join(demo$Group_1104, by = "sample") %>%
  mutate(group = ifelse(group == "L", "P", group)) %>%
  filter(group %in% c("P", "T"))

ggsave(
  file.path(out_dir, "boxplot_bulk.pdf"),
  make_ifi30_boxplot(ifi30_bulk, "group", "IFI30", "In-house Bulk RNA-seq"),
  width = 4, height = 4, device = cairo_pdf, bg = "white"
)
write.csv(ifi30_bulk, file.path(out_dir, "bulk_IFI30.csv"), row.names = FALSE)

ifi30_tcga <- data.frame(
  samplename = colnames(demo$TCGA_LIHC_count_symbol),
  IFI30 = log2(as.numeric(demo$TCGA_LIHC_count_symbol["IFI30", ]) + 1)
) %>%
  left_join(demo$TCGA_group, by = "samplename") %>%
  mutate(TissueType = ifelse(TissueType == "Paratumor", "P", "T")) %>%
  filter(TissueType %in% c("P", "T"))

ggsave(
  file.path(out_dir, "boxplot_TCGA.pdf"),
  make_ifi30_boxplot(ifi30_tcga, "TissueType", "IFI30", "TCGA-LIHC"),
  width = 4, height = 4, device = cairo_pdf, bg = "white"
)
write.csv(ifi30_tcga, file.path(out_dir, "tcga_IFI30.csv"), row.names = FALSE)
