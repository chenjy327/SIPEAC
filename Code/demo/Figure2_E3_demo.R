suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "Code/demo/Figure2_E3_demo.rds"
out_dir  <- if (length(args) >= 2) args[2] else "results/demo/Figure2_E3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(rds_path)

h_keys <- paste0("clone_", demo$pairing_scores$IGH_cloneIds)
l_keys <- paste0("clone_", demo$pairing_scores$IGL_cloneIds)
uh <- sort(unique(h_keys))
ul <- sort(unique(l_keys))
score_mat <- matrix(NA_real_, nrow = length(uh), ncol = length(ul), dimnames = list(uh, ul))
score_mat[cbind(match(h_keys, uh), match(l_keys, ul))] <- demo$pairing_scores$score

run_sipeac_one <- function(input_df, bin_col, score_mat, gt_df, rep_df, thresholds) {
  df <- input_df[grepl("Spatial", input_df$type) & !is.na(input_df[[bin_col]]), , drop = FALSE]
  df$binid <- as.character(df[[bin_col]])
  df$clone_id <- as.character(df$clone_id)
  df$clone_name <- paste(df$locus, df$clone_id, sep = "_")

  df_clone_num <- df %>%
    group_by(clone_name) %>%
    summarise(clone_num = n(), bin_num = n_distinct(binid), .groups = "drop")

  test_mat <- gt_df[gt_df$Hclone %in% df$clone_name, , drop = FALSE]
  input_mat <- table(df$binid, df$clone_name)
  excl_h <- character()
  excl_l <- character()
  out_list <- list()
  n_loop <- 1

  repeat {
    keep_cols <- setdiff(colnames(input_mat), c(excl_h, excl_l))
    if (length(keep_cols) <= 1) break
    h_cols <- grep("^IGH_", keep_cols, value = TRUE)
    l_cols <- grep("^(IGK|IGL)_", keep_cols, value = TRUE)
    if (!length(h_cols) || !length(l_cols)) break

    x1 <- input_mat[, h_cols, drop = FALSE]
    x2 <- input_mat[, l_cols, drop = FALSE]
    vb <- which(rowSums(x1) >= 1 & rowSums(x2) >= 1)
    if (!length(vb)) break

    hmat <- x1[vb, , drop = FALSE]
    lmat <- x2[vb, , drop = FALSE]
    hmax <- apply(hmat, 1, max)
    lmax <- apply(lmat, 1, max)
    bnames <- rownames(hmat)
    hnames <- colnames(hmat)
    lnames <- colnames(lmat)

    bp <- lapply(seq_along(bnames), function(k) {
      eg <- expand.grid(
        Hclone = hnames[which(hmat[k, ] == hmax[k])],
        Lclone = lnames[which(lmat[k, ] == lmax[k])],
        stringsAsFactors = FALSE
      )
      eg$binid <- bnames[k]
      eg$pair_count_expand <- hmax[k] * lmax[k]
      eg
    })
    cur_pair <- bind_rows(bp)
    if (!nrow(cur_pair)) break

    hk <- paste0("clone_", sub("^IGH_", "", cur_pair$Hclone))
    lk <- paste0("clone_", sub("^(IGK|IGL)_", "", cur_pair$Lclone))
    cur_pair$score <- score_mat[cbind(hk, lk)]
    cur_pair$pair_name <- paste(cur_pair$Hclone, cur_pair$Lclone, sep = "_")

    cur_agg <- cur_pair %>%
      group_by(Hclone, Lclone, pair_name) %>%
      summarise(
        pair_count = n(),
        pair_count_expand = sum(pair_count_expand),
        score = first(score),
        .groups = "drop"
      ) %>%
      mutate(pc_dot_s = pair_count * score) %>%
      left_join(df_clone_num, by = c("Hclone" = "clone_name"))

    cur_2 <- cur_agg %>%
      group_by(Lclone) %>%
      filter(pc_dot_s == max(pc_dot_s)) %>%
      ungroup() %>%
      distinct(pair_name, .keep_all = TRUE)

    cur_2_best <- cur_2 %>%
      group_by(Hclone) %>%
      filter(pc_dot_s == max(pc_dot_s)) %>%
      mutate(n_tied = n()) %>%
      ungroup()

    save_pairs <- cur_2_best$pair_name[cur_2_best$n_tied == 1]
    if (!length(save_pairs)) {
      out_list[[n_loop]] <- cur_2
      break
    }

    cur_3 <- cur_2 %>% filter(pair_name %in% save_pairs)
    out_list[[n_loop]] <- cur_3
    excl_h <- c(excl_h, cur_3$Hclone)
    excl_l <- c(excl_l, cur_3$Lclone)
    n_loop <- n_loop + 1
  }

  pred_final <- bind_rows(out_list) %>%
    mutate(pair_count_expand = pair_count_expand * pair_count) %>%
    group_by(Hclone) %>%
    filter(pair_count_expand == max(pair_count_expand)) %>%
    ungroup() %>%
    distinct(pair_name, .keep_all = TRUE)

  bs_num <- as.integer(sub("^Bin", "", bin_col))
  bench <- bind_rows(lapply(thresholds, function(th) {
    pf <- pred_final %>% filter(bin_num >= th)
    pt <- pf %>% filter(Hclone %in% test_mat$Hclone)
    n_h <- sum(grepl("^IGH_", df_clone_num$clone_name) & df_clone_num$bin_num >= th)
    rp <- rep_df %>%
      filter(bin_size == bs_num, threshold == th) %>%
      distinct(pair_prediction, .keep_all = TRUE) %>%
      filter(chainA %in% gt_df$Hclone)
    data.frame(
      bin_size = bs_num,
      threshold = th,
      n_H_clone = n_h,
      n_H_pred = n_distinct(pf$Hclone),
      eff = if (n_h > 0) n_distinct(pf$Hclone) / n_h else NA_real_,
      acc = if (nrow(pt) > 0) sum(pt$pair_name %in% test_mat$pair_name) / nrow(pt) else NA_real_,
      repair_accuracy = if (nrow(rp) > 0) sum(rp$pair_prediction %in% gt_df$pair_name) / nrow(rp) else NA_real_
    )
  }))
  list(pred = pred_final, bench = bench)
}

res_20  <- run_sipeac_one(demo$pairing_input, "Bin20",  score_mat, demo$ground_truth, demo$repair_predictions, demo$metadata$thresholds)
res_50  <- run_sipeac_one(demo$pairing_input, "Bin50",  score_mat, demo$ground_truth, demo$repair_predictions, demo$metadata$thresholds)
res_110 <- run_sipeac_one(demo$pairing_input, "Bin110", score_mat, demo$ground_truth, demo$repair_predictions, demo$metadata$thresholds)
pt24_bench <- bind_rows(res_20$bench, res_50$bench, res_110$bench)
write.csv(pt24_bench, file.path(out_dir, "SIPEAC_Pt24B_pairing_benchmark.csv"), row.names = FALSE)
write.csv(res_50$pred, file.path(out_dir, "SIPEAC_Pt24B_bin50_predictions.csv"), row.names = FALSE)

cmp <- demo$compare_cohort
combined_df <- bind_rows(
  cmp %>% mutate(value = acc, method = "allelic"),
  cmp %>% mutate(value = repair_accuracy, method = "repair")
)
for (bs in c(20, 50, 110)) {
  sub_df <- combined_df %>% filter(bin_size == bs, threshold == 1)
  pval <- signif(wilcox.test(value ~ method, data = sub_df)$p.value, 3)
  p2e <- ggbarplot(
    sub_df, x = "method", y = "value", color = "method",
    palette = c(allelic = "#B03060", repair = "#0B7FAB"),
    add = c("mean_se", "jitter")
  ) +
    labs(x = "", y = "Accuracy", title = paste0("Fig. 2e Bin", bs, " (P = ", pval, ")")) +
    theme_classic(base_size = 9) +
    theme(legend.position = "none")
  ggsave(file.path(out_dir, paste0("Fig2E_accbar_bin", bs, ".pdf")), p2e, width = 3.2, height = 4, device = cairo_pdf, bg = "white")
}

p2f <- ggline(
  combined_df %>% filter(bin_size %in% c(20, 50, 110)),
  x = "threshold", y = "value", color = "method", add = "mean_se",
  palette = c(allelic = "#B03060", repair = "#0B7FAB"), facet.by = "bin_size"
) +
  labs(x = "Minimum bin threshold", y = "Accuracy", title = "Fig. 2f SIPEAC vs Repair") +
  theme_classic(base_size = 9)
ggsave(file.path(out_dir, "Fig2F_accline.pdf"), p2f, width = 8.5, height = 3.8, device = cairo_pdf, bg = "white")

e3b_df <- bind_rows(demo$clone_bin_summary_2, demo$sci_summary_2) %>%
  mutate(Bin_size = factor(Bin_size, levels = c(paste0("Bin", seq(20, 110, 10)), "10X")))
p_e3b_h <- ggbarplot(e3b_df, x = "Bin_size", y = "mean_H_bin", add = "mean_se", fill = "#B03060") +
  labs(x = "Spot resolution", y = "Mean IGH clones per bin", title = "ED Fig. 3b IGH clones/bin") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "FigE3B_clones_per_bin_H.pdf"), p_e3b_h, width = 6, height = 3.8, device = cairo_pdf, bg = "white")

eff_df <- bind_rows(
  cmp %>% transmute(bin_size, threshold, value = eff, method = "allelic"),
  cmp %>% transmute(bin_size, threshold, value = 1.0, method = "repair")
)
p_e3i <- ggline(
  eff_df, x = "threshold", y = "value", color = "method", add = "mean_se",
  palette = c(allelic = "#B03060", repair = "#0B7FAB"), facet.by = "bin_size"
) +
  labs(x = "Minimum bin threshold", y = "Efficiency", title = "ED Fig. 3i Pairing efficiency") +
  theme_classic(base_size = 9)
ggsave(file.path(out_dir, "FigE3I_efficiency.pdf"), p_e3i, width = 8.5, height = 3.8, device = cairo_pdf, bg = "white")

c4_long <- demo$compare_4 %>%
  filter(threshold == 1) %>%
  pivot_longer(cols = c(acc, repair_acc), names_to = "method", values_to = "accuracy") %>%
  mutate(
    method = ifelse(method == "acc", "SIPEAC", "Repair"),
    label = paste0(type, " Bin", bin_size)
  )
p_e3k <- ggbarplot(
  c4_long, x = "label", y = "accuracy", fill = "method",
  position = position_dodge(0.8), add = "mean_se",
  palette = c(SIPEAC = "#B03060", Repair = "#0B7FAB")
) +
  labs(x = "", y = "Accuracy", title = "ED Fig. 3k Stereo-seq vs 10x Visium") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(out_dir, "FigE3K_stereo_vs_visium.pdf"), p_e3k, width = 5.5, height = 4, device = cairo_pdf, bg = "white")

eval_bc_curve <- function(bc_obj, label) {
  all_test <- bc_obj$all_test
  all_test$pair_name <- paste(all_test$chainA, all_test$chainB, sep = "_")
  pred_test <- bc_obj$pred_test
  bind_rows(lapply(c(1, 5, 10, 15, 20), function(th) {
    sp_sub <- pred_test %>% filter(bin_num >= th)
    rp_sub <- bc_obj$repair_list[[as.character(th)]]
    rp_sub$pair_name <- paste(rp_sub$chainA, rp_sub$chainB, sep = "_")
    rp_sub <- rp_sub %>% filter(chainA %in% all_test$chainA) %>% distinct(pair_name, .keep_all = TRUE)
    data.frame(
      patient = label,
      threshold = th,
      SIPEAC = if (nrow(sp_sub) > 0) mean(sp_sub$pair_name %in% all_test$pair_name) else NA_real_,
      Repair = if (nrow(rp_sub) > 0) mean(rp_sub$pair_name %in% all_test$pair_name) else NA_real_
    )
  }))
}

bc_curves <- bind_rows(eval_bc_curve(demo$bc_p1, "BC-P1"), eval_bc_curve(demo$bc_p2, "BC-P2")) %>%
  pivot_longer(cols = c(SIPEAC, Repair), names_to = "method", values_to = "accuracy")
p_e3l <- ggplot(bc_curves, aes(x = factor(threshold), y = accuracy, color = method, group = method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_wrap(~ patient) +
  scale_color_manual(values = c(SIPEAC = "#B03060", Repair = "#0B7FAB")) +
  ylim(0, 1.05) +
  theme_classic(base_size = 9) +
  labs(x = "Minimum bin threshold", y = "Accuracy", title = "ED Fig. 3l External breast cancer validation")
ggsave(file.path(out_dir, "FigE3L_BC_validation.pdf"), p_e3l, width = 6.5, height = 3.5, device = cairo_pdf, bg = "white")
