args <- commandArgs(trailingOnly = TRUE)
out_base <- if (length(args) >= 1) args[1] else "results/demo"

demos <- c("Figure1", "Figure2_E3", "Figure3", "Figure_E1", "Figure_E2", "Figure_E4j")
for (name in demos) {
  status <- system2("Rscript", c(
    file.path("Code", "demo", paste0(name, "_demo.R")),
    file.path("Code", "demo", paste0(name, "_demo.rds")),
    file.path(out_base, name)
  ))
  if (status != 0) stop("Failed: ", name)
}
