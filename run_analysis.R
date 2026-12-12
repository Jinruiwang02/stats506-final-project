# Run the full 24-scenario Monte Carlo simulation from the project root:
#   Rscript run_analysis.R

source("R/functions.R")
dir.create("results", showWarnings = FALSE)

B <- 2000
base_seed <- 5062026
methods <- c("OLS", "HC3", "CR1", "CR3")

grid <- expand.grid(
  G = c(10, 20, 50, 100),
  m = c(20, 100),
  rho = c(0, 0.1, 0.3)
)
grid$seed <- base_seed + seq_len(nrow(grid))
write.csv(grid, "results/scenario_grid.csv", row.names = FALSE)

all_results <- vector("list", nrow(grid))
for (s in seq_len(nrow(grid))) {
  g <- grid[s, ]
  set.seed(g$seed)
  out <- vector("list", B)
  for (b in seq_len(B)) {
    ans <- infer_risk(generate_data(g$G, g$m, g$rho))
    ans$replication <- b
    out[[b]] <- ans
  }
  d <- do.call(rbind, out)
  d$G <- g$G
  d$m <- g$m
  d$rho <- g$rho
  all_results[[s]] <- d
  message(sprintf(
    "Completed scenario %d/%d: G=%d, m=%d, rho=%.1f",
    s, nrow(grid), g$G, g$m, g$rho
  ))
}

raw <- do.call(rbind, all_results)
saveRDS(raw, "results/replications.rds")

cells <- split(raw, interaction(raw$G, raw$m, raw$rho, raw$method, drop = TRUE))
summary_df <- do.call(rbind, lapply(cells, summarize_cell))
summary_df <- summary_df[order(
  summary_df$rho, summary_df$m, summary_df$G,
  match(summary_df$method, methods)
), ]
rownames(summary_df) <- NULL

write.csv(summary_df, "results/summary.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "results/session_info.txt")

source("R/figures.R")
