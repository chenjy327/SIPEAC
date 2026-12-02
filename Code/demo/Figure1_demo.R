suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(ggforce)
  library(scales)
  library(Seurat)
  library(alakazam)
  library(SingleCellExperiment)
  library(scuttle)
  library(dittoSeq)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "Code/demo/Figure1_demo.rds"
out_dir  <- if (length(args) >= 2) args[2] else "results/demo/Figure1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(rds_path)

receptor.sum <- demo$receptor_counts %>%
  mutate(
    type = factor(type, levels = c("IG", "TR", "others")),
    log_ratio = log10(pmax(ratio, 1e-8))
  )

p1b <- ggbarplot(
  receptor.sum, x = "type", y = "log_ratio", color = "type",
  palette = c(IG = "#FF4040", TR = "#E6B800", others = "black"),
  add = c("mean_se", "jitter")
) +
  labs(x = "", y = "log10(fraction)", title = "Fig. 1b") +
  theme_classic(base_size = 10) +
  theme(legend.position = "none", axis.text = element_text(color = "black", face = "bold"))
ggsave(file.path(out_dir, "Fig1B_receptor_fraction.pdf"), p1b, width = 3.5, height = 3.5, device = cairo_pdf, bg = "white")

fill_iso <- c(
  IGHG1 = "#fdc7d4", IGHG2 = "#ef8e89", IGHG3 = "#f6ba59", IGHG4 = "#9fc0d6",
  IGHA1 = "#aacb89", IGHA2 = "#5c9b4a", IGHM = "#7775b6", IGHD = "#caabd0", IGHE = "#225ea8"
)

pie_smrt <- demo$bcr_merge %>%
  filter(locus == "IGH", !is.na(isotype), nzchar(isotype)) %>%
  dplyr::count(isotype, name = "value") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    isotype = factor(isotype, levels = names(fill_iso)),
    label = ifelse(ratio >= 0.05, paste0(isotype, " (", percent, ")"), "")
  ) %>%
  arrange(isotype)

p1c_smrt <- ggpie(
  pie_smrt, "value", label = "label", lab.pos = "in", lab.font = "white",
  fill = "isotype", color = "white", palette = fill_iso
) + ggtitle("Fig. 1c SMRT-seq IGH")
ggsave(file.path(out_dir, "Fig1C_smrt_IgH.pdf"), p1c_smrt, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

pie_sc <- demo$sc_bcr %>%
  filter(sample %in% demo$mrna_list, locus == "IGH") %>%
  mutate(isotype = sub("\\*$", "", substr(c_call, 1, 5))) %>%
  filter(isotype %in% names(fill_iso)) %>%
  dplyr::count(isotype, name = "value") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    isotype = factor(isotype, levels = names(fill_iso)),
    label = ifelse(ratio >= 0.05, paste0(isotype, " (", percent, ")"), "")
  ) %>%
  arrange(isotype)

p1c_sc <- ggpie(
  pie_sc, "value", label = "label", lab.pos = "in", lab.font = "white",
  fill = "isotype", color = "white", palette = fill_iso
) + ggtitle("Fig. 1c scBCR-seq IGH")
ggsave(file.path(out_dir, "Fig1C_sc_IgH.pdf"), p1c_sc, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

bcr_d <- demo$bcr_merge %>%
  mutate(clone_id = paste(sample, clone_id, sep = "_")) %>%
  filter(locus == "IGH")
bcr_clones <- countClones(bcr_d, clone = "clone_id") %>%
  left_join(
    bcr_d %>% distinct(clone_id, bin_id) %>% dplyr::count(clone_id, name = "bin_count"),
    by = "clone_id"
  ) %>%
  mutate(expand_type = case_when(
    bin_count >= 10 ~ "Expanded >= 10",
    bin_count == 1  ~ "Singleton",
    TRUE            ~ "Expanded < 10"
  ))
pie_1d <- bcr_clones %>%
  dplyr::count(expand_type, name = "value") %>%
  mutate(ratio = value / sum(value), percent = percent(ratio, accuracy = 0.1))

fill_exp <- c("Expanded >= 10" = "#946625", "Expanded < 10" = "#edb55a", "Singleton" = "#65a3d1")
p1d <- ggplot() +
  geom_arc_bar(data = pie_1d, stat = "pie", aes(x0 = 0, y0 = 0, r0 = 1, r = 2, amount = ratio, fill = expand_type)) +
  scale_fill_manual(values = fill_exp) +
  coord_fixed() +
  theme_void() +
  ggtitle("Fig. 1d SMRT IGH expansion")
ggsave(file.path(out_dir, "Fig1D_smrt_IgH_expansion.pdf"), p1d, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

sce_obj <- as.SingleCellExperiment(demo$seurat_obj_1e)
ct_colors <- c(
  "B" = "#238B45", "Plasma" = "#FDBF6F", "T" = "#CE1256", "Myeloid" = "#6A3D9A",
  "Endothelial" = "#1F78B4", "Fibroblast" = "#DF65B0", "Tumor&Hepatocyte" = "#C9BEE8"
)
sce_obj$cell_type <- factor(sce_obj$SpotLight_Anno, levels = names(ct_colors))
markers_1e <- intersect(
  c("CD19", "MS4A1", "JCHAIN", "MZB1", "CD3D", "CD3E", "CD68", "CD163",
    "VWF", "PECAM1", "ACTA2", "COL1A1", "APOA2", "GPC3", "AKR1B10"),
  rownames(sce_obj)
)
celltype_means <- aggregateAcrossCells(
  sce_obj, ids = sce_obj$cell_type, statistics = "mean",
  use.assay.type = "logcounts", subset.row = markers_1e
)

cairo_pdf(file.path(out_dir, "Fig1E_marker_heatmap.pdf"), width = 5, height = 6, bg = "white")
dittoHeatmap(
  object = celltype_means, assay = "logcounts",
  cluster_cols = FALSE, cluster_rows = FALSE,
  heatmap.colors = colorRampPalette(c("#06a7cd", "white", "#e74a32"))(100),
  scaled.to.max = FALSE, annot.by = "ids", annot.colors = ct_colors
)
dev.off()

b_sc <- demo$B_sub_meta %>%
  mutate(Subtype = case_when(
    sub_celltype == "Naive_B" ~ "Naive_B",
    sub_celltype == "Plasma"  ~ "Plasma",
    TRUE                      ~ "Non_Naive_B"
  )) %>%
  dplyr::count(sampleid, Subtype, name = "count") %>%
  inner_join(demo$sc_sample_totals, by = "sampleid") %>%
  mutate(pc_ratio = count / count_all, group = "singlecell")

st_tot <- demo$meta_anno %>% dplyr::count(SampleID, name = "spatial_count_all")
b_st <- demo$meta_anno %>%
  filter(SpotLight_Anno %in% c("B", "Plasma")) %>%
  mutate(Subtype = case_when(
    CellSubType == "NaiveB" ~ "Naive_B",
    CellSubType == "Plasma" ~ "Plasma",
    TRUE                    ~ "Non_Naive_B"
  )) %>%
  dplyr::count(SampleID, Subtype, name = "spatial_count") %>%
  left_join(st_tot, by = "SampleID") %>%
  transmute(sampleid = SampleID, Subtype, pc_ratio = spatial_count / spatial_count_all, group = "stereo seq")

for (sub_nm in c("Plasma", "Naive_B", "Non_Naive_B")) {
  df_g <- bind_rows(
    b_sc %>% filter(Subtype == sub_nm) %>% select(sampleid, Subtype, pc_ratio, group),
    b_st %>% filter(Subtype == sub_nm) %>% select(sampleid, Subtype, pc_ratio, group)
  )
  df_g$pc_fold <- df_g$pc_ratio / mean(df_g$pc_ratio[df_g$group == "singlecell"])
  p1g <- ggbarplot(
    df_g, x = "group", y = "pc_fold", color = "group",
    palette = c("stereo seq" = "#ED7179", "singlecell" = "#FFCCBF"),
    add = c("mean_se", "jitter"), legend = "none"
  ) +
    labs(x = "", y = "Fold Change", title = paste("Fig. 1g", sub_nm)) +
    stat_compare_means(method = "wilcox.test", label = "p.format") +
    theme_classic(base_size = 9)
  ggsave(file.path(out_dir, paste0("Fig1G_", sub_nm, "_fold.pdf")), p1g, width = 3.2, height = 4, device = cairo_pdf, bg = "white")
}

rank_df <- bind_rows(lapply(unique(demo$bcr_merge$sample), function(smp) {
  sub_b <- demo$bcr_merge %>%
    filter(sample == smp, !is.na(cell_annotation), !is.na(Bin50))
  a <- as.data.frame(table(sub_b$cell_annotation, sub_b$Bin50)) %>% filter(Freq > 0)
  a$Var1 <- as.character(a$Var1)
  a$Var1[a$Var1 %in% c("Hepatocyte", "Tumor", "Tumor&Hepatocyte")] <- "Tumor&Hepatocyte"
  a %>%
    group_by(Var1) %>%
    summarise(mean = mean(Freq), .groups = "drop") %>%
    arrange(desc(mean)) %>%
    mutate(rank = row_number(), sample = smp)
}))

pie_1h <- rank_df %>%
  filter(rank == 1) %>%
  dplyr::count(Var1, name = "value") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    label = paste0(Var1, " (", percent, ")")
  )
p1h <- ggpie(
  pie_1h, x = "value", label = "label", fill = "Var1", color = "white",
  lab.pos = "in", lab.font = "white", palette = ct_colors
) + ggtitle("Fig. 1h Top BCR cell type")
ggsave(file.path(out_dir, "Fig1H_BCR_rank_pie.pdf"), p1h, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")
