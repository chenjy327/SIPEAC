#### ssDNA 与三种分辨率的配对准确率比较 ====
PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
data_dir <- file.path(PROJECT_ROOT, "data")
source("Code/utils_io.R")
table_dir <- file.path(dirs$tables, "hzy", "ssDNA")
library(dplyr)
library(glue)
library(rstatix)

base_dir <- table_dir

bin_sizes <- c(20L, 50L, 110L)

df_old <- bind_rows(lapply(bin_sizes, function(bs) {
    f <- file.path(base_dir, glue("acc_eff_old_gold_bin{bs}.csv"))
    if (!file.exists(f)) {
        warning("缺少文件: ", f)
        return(NULL)
    }
    read.csv(f) %>% mutate(group = glue("old bin{bs}"))
}))

df_ssdna <- read.csv(file.path(base_dir, "acc_eff_ssDNA_vs_scRNA_gold_bin.csv")) %>% mutate(group = "ssDNA")

bin_labels_present <- unique(df_old$group)

group_levels <- c("ssDNA", bin_labels_present)

df_plot <- bind_rows(df_old, df_ssdna) %>% filter(!is.na(acc)) %>% mutate(group = factor(group,
    levels = group_levels))

n_by_group <- df_plot %>% count(group)

fit <- aov(acc ~ group, data = df_plot)

anova_p <- summary(fit)[[1]][["Pr(>F)"]][1]

tukey <- tukey_hsd(df_plot, acc ~ group) %>% filter(group1 == "ssDNA" | group2 == "ssDNA") %>% mutate(group1 = factor(group1,
    levels = group_levels), group2 = factor(group2, levels = group_levels), p.adj.format = format.pval(p.adj,
    digits = 3, eps = 1e-04)) %>% arrange(group2)

print(n_by_group)
print(summary(fit))
print(tukey)
