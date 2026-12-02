suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(Seurat)
  library(ComplexHeatmap)
  library(corrplot)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "Code/demo/Figure_E2_demo.rds"
out_dir  <- if (length(args) >= 2) args[2] else "results/demo/Figure_E2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(rds_path)
reg_pal <- c(Tumor = "#E64B35", Invasive_zone = "#F39B7F", Paratumor = "#4DBBD5")

map_region <- function(x) {
  case_when(
    x %in% c("Tumor_tissue", "Tumor_side_of_Margin_area")         ~ "Tumor",
    x == "Tumor_capsule"                                          ~ "Invasive_zone",
    x %in% c("Paratumor_tissue", "Paratumor_side_of_Margin_area") ~ "Paratumor",
    TRUE                                                          ~ NA_character_
  )
}

meta_reg <- demo$meta_anno %>% mutate(region = map_region(Bin_Region)) %>% filter(!is.na(region))
reg_spots <- meta_reg %>% count(SampleID, region, name = "n_spots")
bcr_reg <- demo$bcr_merge %>%
  mutate(region = map_region(Bin_Region)) %>%
  filter(!is.na(region)) %>%
  count(sample, region, name = "n_bcr") %>%
  inner_join(reg_spots, by = c("sample" = "SampleID", "region")) %>%
  mutate(
    density = n_bcr / n_spots,
    region = factor(region, levels = names(reg_pal))
  )

p2b <- ggboxplot(bcr_reg, x = "region", y = "density", color = "region", add = "jitter", palette = reg_pal) +
  stat_compare_means(comparisons = list(c("Tumor", "Paratumor")), method = "wilcox.test") +
  labs(x = "", y = "BCR transcripts per Bin50 spot", title = "ED Fig. 2b Regional BCR density") +
  theme_classic(base_size = 9) +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "FigE2B_bcr_density.pdf"), p2b, width = 4.2, height = 4, device = cairo_pdf, bg = "white")

share_rows <- bind_rows(lapply(names(demo$shared_h_list), function(pt) {
  demo$shared_h_list[[pt]] %>%
    filter(region %in% names(reg_pal)) %>%
    group_by(region) %>%
    summarise(
      patient = pt,
      n_total = n(),
      n_shared = sum(region_shared_main == "Shared", na.rm = TRUE),
      share_ratio = n_shared / n_total,
      .groups = "drop"
    )
})) %>% mutate(region = factor(region, levels = names(reg_pal)))

p2c <- ggboxplot(share_rows, x = "region", y = "share_ratio", color = "region", add = "jitter", palette = reg_pal) +
  stat_compare_means(comparisons = list(c("Tumor", "Invasive_zone"), c("Invasive_zone", "Paratumor")), method = "wilcox.test") +
  labs(x = "", y = "Shared BCR proportion", title = "ED Fig. 2c Regional clone sharing") +
  theme_classic(base_size = 9) +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "FigE2C_share_ratio.pdf"), p2c, width = 4.2, height = 4, device = cairo_pdf, bg = "white")

pt12_sh <- demo$shared_h_list[["Pt12"]]
regs <- intersect(c("Tumor", "Invasive_zone", "Paratumor", "PBMC"), unique(pt12_sh$region))
reg_list <- setNames(lapply(regs, function(rg) unique(pt12_sh$clone_name[pt12_sh$region == rg])), regs)
comb_m <- make_comb_mat(reg_list)

cairo_pdf(file.path(out_dir, "FigE2D_Pt12_upset.pdf"), width = 6.5, height = 4.2, bg = "white")
draw(UpSet(
  comb_m,
  comb_order = order(comb_size(comb_m), decreasing = TRUE),
  top_annotation = upset_top_annotation(comb_m, add_numbers = TRUE),
  right_annotation = upset_right_annotation(comb_m, add_numbers = TRUE)
))
dev.off()

tls_reg <- meta_reg %>%
  group_by(SampleID, region) %>%
  summarise(tls_ratio = mean(!grepl("_NA$", TLS_Final)), .groups = "drop") %>%
  mutate(region = factor(region, levels = names(reg_pal)))

p2e <- ggboxplot(tls_reg, x = "region", y = "tls_ratio", color = "region", add = "jitter", palette = reg_pal) +
  labs(x = "", y = "TLS spot fraction", title = "ED Fig. 2e Regional TLS ratio") +
  theme_classic(base_size = 9) +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "FigE2E_region_TLS_ratio.pdf"), p2e, width = 4.2, height = 4, device = cairo_pdf, bg = "white")

chk_obj <- demo$chemokine_obj
chk_genes <- intersect(demo$chk_12$V1, rownames(chk_obj))
Idents(chk_obj) <- "SpotLight_Anno"
p2h <- DotPlot(chk_obj, features = chk_genes) +
  RotatedAxis() +
  ggtitle("ED Fig. 2h 12-Chemokine expression") +
  theme(plot.title = element_text(size = 11, hjust = 0.5))
ggsave(file.path(out_dir, "FigE2H_chemokine_dotplot.pdf"), p2h, width = 7.2, height = 4.4, device = cairo_pdf, bg = "white")

cnt_m <- as.matrix(GetAssayData(chk_obj, assay = "RNA", slot = "data")[chk_genes, , drop = FALSE])
bins_st <- colnames(cnt_m)
bcr_pt11 <- demo$bcr_merge %>% filter(sample == "Pt11T")
tcr_pt11 <- demo$tcr_merge %>% filter(sample == "Pt11T")
chain_df <- data.frame(
  IGH = as.numeric(table(factor(bcr_pt11$Bin50[bcr_pt11$locus == "IGH"], levels = bins_st))),
  IGK = as.numeric(table(factor(bcr_pt11$Bin50[bcr_pt11$locus == "IGK"], levels = bins_st))),
  IGL = as.numeric(table(factor(bcr_pt11$Bin50[bcr_pt11$locus == "IGL"], levels = bins_st))),
  TCR = as.numeric(table(factor(tcr_pt11$Bin50_BinID, levels = bins_st)))
)
cor_mat <- suppressWarnings(cor(chain_df, t(cnt_m), method = "spearman"))
cor_mat[is.na(cor_mat)] <- 0

cairo_pdf(file.path(out_dir, "FigE2I_receptor_chemokine_cor.pdf"), width = 7, height = 3.6, bg = "white")
corrplot(
  cor_mat, method = "color", is.corr = FALSE, tl.col = "black", tl.cex = 0.85,
  title = "ED Fig. 2i Receptor-Chemokine Spearman correlation", mar = c(0, 0, 2, 0)
)
dev.off()
