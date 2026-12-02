#### 肝母细胞瘤标题下的CRC重复草稿
stop("CRC重复草稿，不作为肝母细胞瘤分析。")
PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
data_dir <- file.path(PROJECT_ROOT, "data")
source("Code/Extended_Analyses/R/io.R")
source("Code/Extended_Analyses/R/plot.R")
input_dir <- file.path(data_dir, "hzy")
processed_dir <- file.path(dirs$processed, "hzy")
table_dir <- file.path(dirs$tables, "hzy")
figure_dir <- file.path(dirs$figures, "hzy")
library(dplyr)
library(glue)
library(stringr)
library(ggplot2)
library(ggpubr)
library(scales)
library(ggforce)
library(rlang)

CRC_sample <- c("4272_PT", "3992_PT", "4273_PT", "3969_PT", "4265_PT", "4288_PT", "4043_PT", "4194_PT")

CRC_merged <- read.csv(file.path(input_dir, "result/05.BCR_TCR/CRC_BCR.csv"), header = T, check.names = F, 
    row.names = 1)

CRC_IgH <- subset(CRC_merged, chain %in% c("IGH"))

pie_df <- CRC_IgH %>% filter(c_gene %in% c("IGHA1", "IGHA2", "IGHD", "IGHE", "IGHG1", "IGHG2", "IGHG3", 
    "IGHG4", "IGHM")) %>% dplyr::group_by(c_gene) %>% dplyr::summarise(value = n())

pie_df$ratio <- pie_df$value/sum(pie_df$value)

pie_df$percent <- scales::percent(pie_df$ratio, accuracy = 0.1)

pie_df$ratio <- pie_df$value/sum(pie_df$value)

pie_df$percent <- scales::percent(pie_df$ratio, accuracy = 0.1)

fill_colors <- c("#fdc7d4", "#ef8e89", "#f6ba59", "#9fc0d6", "#aacb89", "#5c9b4a", "#7775b6", "#caabd0", 
    "#225ea8")

names(fill_colors) <- c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE")

labs <- paste0("n=", pie_df$value, "\n", " (", pie_df$percent, ")")

total_num <- sum(pie_df$value)

pie_df$c_gene <- factor(pie_df$c_gene, levels = c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", 
    "IGHM", "IGHD", "IGHE"))

p <- ggpie(pie_df, "value", label = labs, lab.pos = "in", lab.font = "black", fill = "c_gene", color = NA, 
    palette = fill_colors) + labs(title = "CRC")

dir.create(dirname(glue(file.path(figure_dir, "isotype/scRNA_CRC_IGH"))), recursive = TRUE, showWarnings = FALSE)

save_plot(p, glue(file.path(figure_dir, "isotype/scRNA_CRC_IGH")), if_pdf = T, width = 4, height = 4)

df_iso <- CRC_IgH %>% filter(c_gene %in% c("IGHA1", "IGHA2", "IGHD", "IGHE", "IGHG1", "IGHG2", "IGHG3", 
    "IGHG4", "IGHM"))

result <- df_iso %>% group_by(c_gene) %>% summarise(total_umis = sum(umis, na.rm = TRUE)) %>% mutate(proportion = total_umis/sum(total_umis))

result$percent <- scales::percent(result$proportion, accuracy = 0.1)

fill_colors <- c("#fdc7d4", "#ef8e89", "#f6ba59", "#9fc0d6", "#aacb89", "#5c9b4a", "#7775b6", "#caabd0", 
    "#225ea8")

names(fill_colors) <- c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE")

labs <- paste0("n=", result$total_umis, "\n", " (", result$percent, ")")

total_num <- sum(result$total_umis)

result$c_gene <- factor(result$c_gene, levels = c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", 
    "IGHM", "IGHD", "IGHE"))

p <- ggpie(result, "total_umis", label = labs, lab.pos = "in", lab.font = "black", fill = "c_gene", 
    color = NA, palette = fill_colors) + labs(title = "CRC")

p

dir.create(dirname(glue(file.path(figure_dir, "isotype/scRNA_CRC_IGH_umi"))), recursive = TRUE, 
    showWarnings = FALSE)

save_plot(p, glue(file.path(figure_dir, "isotype/scRNA_CRC_IGH_umi")), if_pdf = T, width = 4, height = 4)

CRC_IgH <- subset(CRC_merged, chain %in% c("IGH"))

CRC_IgH$clone_name <- paste(CRC_IgH$orig.ident, CRC_IgH$raw_clonotype_id, sep = "_")

bcr_smrt_clones <- my_countClones(CRC_IgH, clone = "clone_name")

df_pie <- bcr_smrt_clones %>% dplyr::mutate(expand_type = case_when(seq_count == 1 ~ "singleton", 
    seq_count >= 10 ~ "clone size ≥ 10", T ~ "clone size < 10"))

IGH_pie_df <- df_pie %>% group_by(expand_type) %>% summarise(value = n(), .groups = "drop") %>% 
    mutate(ratio = value/sum(value), percent = scales::percent(ratio, accuracy = 0.1), label = paste0(expand_type, 
        "\n", " (", percent, ")"))

IGH_pie_df$expand_type <- factor(IGH_pie_df$expand_type, levels = c("singleton", "clone size < 10", 
    "clone size ≥ 10"))

fill_colors <- c("#65a3d1", "#edb55a", "#946625")

names(fill_colors) <- c("singleton", "clone size < 10", "clone size ≥ 10")

total_clones <- sum(IGH_pie_df$value)

p <- ggplot(data = IGH_pie_df) + ggforce::geom_arc_bar(stat = "pie", aes(x0 = 0, y0 = 0, r0 = 1, 
    r = 2, amount = ratio, fill = expand_type)) + geom_text(aes(x = 1.5 * sin(2 * pi * (cumsum(ratio) - 
    ratio/2)/sum(ratio)), y = 1.5 * cos(2 * pi * (cumsum(ratio) - ratio/2)/sum(ratio)), label = label), 
    size = 4, color = "black") + annotate("text", x = 0, y = 0, label = glue("total = {total_clones}"), 
    size = 8, fontface = "bold", color = "black") + scale_fill_manual(values = fill_colors) + theme(legend.position = "none") + 
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.ticks = element_blank(), 
        axis.text.y = element_blank(), axis.text.x = element_blank(), legend.title = element_blank(), 
        panel.border = element_blank(), panel.background = element_blank()) + labs(title = "CRC", 
    x = "", y = "")

dir.create(dirname(glue(file.path(figure_dir, "isotype/scRNA_CRC_expand_IGH"))), recursive = TRUE, 
    showWarnings = FALSE)

save_plot(p, glue(file.path(figure_dir, "isotype/scRNA_CRC_expand_IGH")), if_pdf = T, width = 6, 
    height = 6)

all_sample <- c("3992B", "4272T", "4288T", "CLD11", "CLD13", "CLD14", "G617", "G620", "G637", "NL_1", 
    "NL_2", "NL_3")

BCR_heavy <- readRDS(file.path(input_dir, "result/06.SMRTseq/merge_BCR_heavy.rds"))

df_list <- list()

for (cur_sample in c("3992B", "4272T", "4288T")) {
    df_barcode <- read.csv(glue(file.path(input_dir, "spatial_bin/Convertbin/{cur_sample}_dedup.info.BinID.50.csv")), 
        sep = "\t")
    df_list[[cur_sample]] <- BCR_heavy %>% filter(sampleid == cur_sample & barcode %in% df_barcode$BC)
}

df_merge <- bind_rows(df_list)

df_merge <- df_merge %>% mutate(isotype = str_split_i(c_call, "\\*", 1))

df_merge$isotype[df_merge$isotype == "IGHG4A"] <- "IGHG4"

df_merge <- filter(df_merge, isotype %in% c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", 
    "IGHM", "IGHD", "IGHE"))

table(df_merge$isotype)

pie_data <- df_merge %>% count(isotype) %>% mutate(Percentage = n/sum(n) * 100, label = paste0(isotype, 
    "\n", round(Percentage, 1), "%"))

pie_df <- df_merge %>% dplyr::group_by(isotype) %>% dplyr::summarise(value = n())

pie_df$ratio <- pie_df$value/sum(pie_df$value)

pie_df$percent <- percent(pie_df$ratio, accuracy = 0.1)

pie_df$isotype <- factor(pie_df$isotype, levels = c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", 
    "IGHA2", "IGHM", "IGHD", "IGHE"))

fill_colors <- c("#fdc7d4", "#ef8e89", "#f6ba59", "#9fc0d6", "#aacb89", "#5c9b4a", "#7775b6", "#caabd0", 
    "#225ea8")

names(fill_colors) <- c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE")

labs <- paste0(pie_df$isotype, " (", pie_df$percent, ")")

p <- ggpie(pie_df, "value", label = labs, lab.pos = "in", lab.font = "black", fill = "isotype", 
    color = NULL, palette = fill_colors) + labs(title = "CRC")

p

dir.create(dirname(glue(file.path(figure_dir, "isotype/IgH_CRC"))), recursive = TRUE, showWarnings = FALSE)

save_plot(p, glue(file.path(figure_dir, "isotype/IgH_CRC")), if_pdf = T, width = 4, height = 4)

df_list <- list()

for (cur_sample in c("3992B", "4272T", "4288T")) {
    print(cur_sample)
    df_barcode <- read.csv(glue(file.path(input_dir, "spatial_bin/Convertbin/{cur_sample}_dedup.info.BinID.50.csv")), 
        sep = "\t")
    df_list[[cur_sample]] <- BCR_heavy %>% filter(sampleid == cur_sample & barcode %in% df_barcode$BC)
}

df_merge <- bind_rows(df_list)

df_merge <- df_merge %>% mutate(isotype = str_split_i(c_call, "\\*", 1))

df_merge$isotype[df_merge$isotype == "IGHG4A"] <- "IGHG4"

df_merge <- filter(df_merge, isotype %in% c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", 
    "IGHM", "IGHD", "IGHE"))

table(df_merge$isotype)

df_merge$clone_name <- paste(df_merge$sampleid, df_merge$clone_id, sep = "_")

bcr_smrt_clones <- my_countClones(df_merge, clone = "clone_name")

df_pie <- bcr_smrt_clones %>% dplyr::mutate(expand_type = case_when(seq_count == 1 ~ "singleton", 
    seq_count >= 10 ~ "clone size ≥ 10", T ~ "clone size < 10"))

IGH_pie_df <- df_pie %>% group_by(expand_type) %>% summarise(value = n(), .groups = "drop") %>% 
    mutate(ratio = value/sum(value), percent = scales::percent(ratio, accuracy = 0.1), label = paste0(expand_type, 
        "\n", " (", percent, ")"))

IGH_pie_df$expand_type <- factor(IGH_pie_df$expand_type, levels = c("singleton", "clone size < 10", 
    "clone size ≥ 10"))

fill_colors <- c("#65a3d1", "#edb55a", "#946625")

names(fill_colors) <- c("singleton", "clone size < 10", "clone size ≥ 10")

total_clones <- sum(IGH_pie_df$value)

p <- ggplot(data = IGH_pie_df) + ggforce::geom_arc_bar(stat = "pie", aes(x0 = 0, y0 = 0, r0 = 1, 
    r = 2, amount = ratio, fill = expand_type)) + geom_text(aes(x = 1.5 * sin(2 * pi * (cumsum(ratio) - 
    ratio/2)/sum(ratio)), y = 1.5 * cos(2 * pi * (cumsum(ratio) - ratio/2)/sum(ratio)), label = label), 
    size = 4, color = "black") + annotate("text", x = 0, y = 0, label = glue("total = {total_clones}"), 
    size = 8, fontface = "bold", color = "black") + scale_fill_manual(values = fill_colors) + theme(legend.position = "none") + 
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.ticks = element_blank(), 
        axis.text.y = element_blank(), axis.text.x = element_blank(), legend.title = element_blank(), 
        panel.border = element_blank(), panel.background = element_blank()) + labs(title = "CRC", 
    x = "", y = "")

dir.create(dirname(glue(file.path(figure_dir, "isotype/Expand_CRC"))), recursive = TRUE, showWarnings = FALSE)

save_plot(p, glue(file.path(figure_dir, "isotype/Expand_CRC")), if_pdf = T, width = 6, height = 6)

