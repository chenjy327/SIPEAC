suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(ggforce)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "Code/demo/Figure_E1_demo.rds"
out_dir  <- if (length(args) >= 2) args[2] else "results/demo/Figure_E1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(rds_path)

p_all <- bind_rows(
  demo$P1 %>% mutate(sample = "P1"),
  demo$P2 %>% mutate(sample = "P2")
) %>%
  mutate(
    isotype = substr(allCHitsWithScore, 1, 5),
    isotype = ifelse(isotype %in% c("IGHM*", "IGHD*", "IGHE*", "IGKC*"), substr(isotype, 1, 4), isotype),
    isotype = ifelse(grepl("^IGLC", isotype), "IGLC", isotype)
  )

fill_igh <- c(
  IGHG1 = "#fdc7d4", IGHG2 = "#ef8e89", IGHG3 = "#f6ba59", IGHG4 = "#9fc0d6",
  IGHA1 = "#aacb89", IGHA2 = "#5c9b4a", IGHM = "#7775b6", IGHD = "#caabd0", IGHE = "#225ea8"
)
fill_igl <- c(IGKC = "#f6ba59", IGLC = "#9fc0d6")

smrt_igh <- p_all %>%
  filter(isotype %in% names(fill_igh)) %>%
  group_by(isotype) %>%
  summarise(value = sum(cloneCount), .groups = "drop") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    isotype = factor(isotype, levels = names(fill_igh)),
    label = ifelse(ratio >= 0.05, paste0(isotype, " (", percent, ")"), "")
  ) %>%
  arrange(isotype)

p_f1 <- ggpie(smrt_igh, "value", label = "label", lab.pos = "in", lab.font = "white",
              fill = "isotype", color = "white", palette = fill_igh) +
  ggtitle("ED Fig. 1f BC SMRT-seq IGH")
ggsave(file.path(out_dir, "FigE1F_BC_smrt_IGH.pdf"), p_f1, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

smrt_igl <- p_all %>%
  filter(isotype %in% c("IGKC", "IGLC")) %>%
  group_by(isotype) %>%
  summarise(value = sum(cloneCount), .groups = "drop") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    label = paste0(isotype, " (", percent, ")")
  )

p_f2 <- ggpie(smrt_igl, "value", label = "label", lab.pos = "in", lab.font = "white",
              fill = "isotype", color = "white", palette = fill_igl) +
  ggtitle("ED Fig. 1f BC SMRT-seq IGK/IGL")
ggsave(file.path(out_dir, "FigE1F_BC_smrt_IGKL.pdf"), p_f2, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

sc_bcr <- demo$sc_bcr
sc_igh <- sc_bcr %>%
  filter(chain == "IGH", nzchar(c_gene)) %>%
  mutate(isotype = ifelse(c_gene %in% names(fill_igh), c_gene, substr(c_gene, 1, 5))) %>%
  filter(isotype %in% names(fill_igh)) %>%
  count(isotype, name = "value") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    isotype = factor(isotype, levels = names(fill_igh)),
    label = ifelse(ratio >= 0.05, paste0(isotype, " (", percent, ")"), "")
  ) %>%
  arrange(isotype)

p_f3 <- ggpie(sc_igh, "value", label = "label", lab.pos = "in", lab.font = "white",
              fill = "isotype", color = "white", palette = fill_igh) +
  ggtitle("ED Fig. 1f BC scBCR-seq IGH")
ggsave(file.path(out_dir, "FigE1F_BC_sc_IGH.pdf"), p_f3, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

sc_igl <- sc_bcr %>%
  filter(chain %in% c("IGK", "IGL"), nzchar(c_gene)) %>%
  mutate(isotype = ifelse(grepl("^IGLC", c_gene), "IGLC", "IGKC")) %>%
  count(isotype, name = "value") %>%
  mutate(
    ratio = value / sum(value),
    percent = percent(ratio, accuracy = 0.1),
    label = paste0(isotype, " (", percent, ")")
  )

p_f4 <- ggpie(sc_igl, "value", label = "label", lab.pos = "in", lab.font = "white",
              fill = "isotype", color = "white", palette = fill_igl) +
  ggtitle("ED Fig. 1f BC scBCR-seq IGK/IGL")
ggsave(file.path(out_dir, "FigE1F_BC_sc_IGKL.pdf"), p_f4, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

fill_exp <- c("Expanded >= 10" = "#946625", "Expanded < 10" = "#edb55a", "Singleton" = "#65a3d1")

sci_clone <- bind_rows(
  demo$sci_p1_clone %>% mutate(sample = "P1") %>% select(-any_of("locus")),
  demo$sci_p2_clone %>% mutate(sample = "P2") %>% select(-any_of("locus"))
) %>%
  mutate(clone_id = paste(sample, cloneid, sep = "_")) %>%
  filter(grepl("IGH", cloneid)) %>%
  count(clone_id, name = "bin_count") %>%
  mutate(expand_type = case_when(
    bin_count >= 10 ~ "Expanded >= 10",
    bin_count == 1  ~ "Singleton",
    TRUE            ~ "Expanded < 10"
  ))
pie_g1 <- sci_clone %>% count(expand_type, name = "value") %>% mutate(ratio = value / sum(value))
p_g1 <- ggplot() +
  geom_arc_bar(data = pie_g1, stat = "pie", aes(x0 = 0, y0 = 0, r0 = 1, r = 2, amount = ratio, fill = expand_type)) +
  scale_fill_manual(values = fill_exp) +
  coord_fixed() +
  theme_void() +
  ggtitle(paste0("ED Fig. 1g BC SMRT-seq IGH (n=", sum(pie_g1$value), ")"))
ggsave(file.path(out_dir, "FigE1G_BC_smrt_expansion.pdf"), p_g1, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")

sc_exp <- sc_bcr %>%
  filter(chain == "IGH", nzchar(c_gene)) %>%
  count(raw_clonotype_id, name = "count") %>%
  mutate(expand_type = case_when(
    count >= 10 ~ "Expanded >= 10",
    count == 1  ~ "Singleton",
    TRUE        ~ "Expanded < 10"
  ))
pie_g2 <- sc_exp %>% count(expand_type, name = "value") %>% mutate(ratio = value / sum(value))
p_g2 <- ggplot() +
  geom_arc_bar(data = pie_g2, stat = "pie", aes(x0 = 0, y0 = 0, r0 = 1, r = 2, amount = ratio, fill = expand_type)) +
  scale_fill_manual(values = fill_exp) +
  coord_fixed() +
  theme_void() +
  ggtitle(paste0("ED Fig. 1g BC scBCR-seq IGH (n=", sum(pie_g2$value), ")"))
ggsave(file.path(out_dir, "FigE1G_BC_sc_expansion.pdf"), p_g2, width = 4.5, height = 4.5, device = cairo_pdf, bg = "white")
