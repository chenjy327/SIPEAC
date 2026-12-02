suppressPackageStartupMessages({
  library(dplyr)
  library(igraph)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "Code/demo/Figure3_demo.rds"
out_dir  <- if (length(args) >= 2) args[2] else "results/demo/Figure3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(rds_path)
bcr_map <- demo$bcr_smrt_merge %>% distinct(sequence_id, .keep_all = TRUE)
b_types <- c("MemoryB", "NaiveB", "other_B", "Plasma", "GCB")

tree_node_summaries <- list()
for (tree_nm in names(demo$tree_graphs)) {
  gdf <- demo$tree_graphs[[tree_nm]]
  tree_node_summaries[[tree_nm]] <- bind_rows(lapply(seq_len(nrow(gdf)), function(i) {
    seqs <- trimws(unlist(strsplit(as.character(gdf$sequence_merge[i]), ",")))
    matched <- bcr_map[bcr_map$sequence_id %in% seqs, , drop = FALSE]
    cts <- unique(na.omit(matched$cell_subtype))
    b_hit <- intersect(cts, b_types)
    data.frame(
      tree_id = tree_nm,
      node = gdf$to[i],
      parent = gdf$from[i],
      order = gdf$order[i],
      weight = gdf$weight[i],
      label = gdf$label[i],
      isotype = ifelse(is.na(gdf$isotype[i]), "Root/Inferred", gdf$isotype[i]),
      n_seqs = length(seqs),
      cell_subtype = if (length(b_hit)) b_hit[1] else if (length(cts)) cts[1] else NA_character_
    )
  }))

  edges <- gdf %>% filter(from != to) %>% select(from, to, weight)
  if (nrow(edges) > 0) {
    g <- graph_from_data_frame(edges, directed = TRUE)
    v_lbl <- setNames(gdf$label, gdf$to)[V(g)$name]
    v_type <- gdf$type[match(V(g)$name, gdf$to)]
    v_col <- ifelse(
      V(g)$name == "Germline", "#222222",
      ifelse(grepl("^Inferred", V(g)$name), "#B0B0B0",
      ifelse(!is.na(v_type) & v_type != "other_ig", "#1F78B4", "#F09AB7"))
    )
    cairo_pdf(file.path(out_dir, paste0("Fig3H_tree_", tree_nm, ".pdf")), width = 5.5, height = 4.5, bg = "white")
    plot(
      g, layout = layout_as_tree(g, root = "Germline"),
      vertex.label = v_lbl, vertex.color = v_col, vertex.size = 20,
      vertex.label.cex = 0.75, vertex.label.color = "white",
      edge.label = edges$weight, edge.label.color = "#D62728", edge.arrow.size = 0.4,
      main = paste("TLS lineage tree:", tree_nm)
    )
    dev.off()
  }
}

write.csv(bind_rows(tree_node_summaries), file.path(out_dir, "Fig3H_tree_node_annotations.csv"), row.names = FALSE)
