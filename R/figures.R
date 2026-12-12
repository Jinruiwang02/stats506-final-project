# Generate the main rejection-rate figure and width table from results/summary.csv.

plot_rejection_rates <- function(summary_df) {
  methods <- c("OLS", "HC3", "CR1", "CR3")
  colors <- c(OLS = "#333333", HC3 = "#0072B2", CR1 = "#D55E00", CR3 = "#009E73")
  pchs <- c(16, 17, 15, 18)
  ltys <- c(1, 2, 3, 4)

  par(
    mfrow = c(2, 3),
    mar = c(2.5, 3.2, 2.0, 0.6),
    oma = c(3.8, 0.8, 0.4, 0.2),
    mgp = c(1.9, 0.6, 0),
    cex = 0.82
  )

  for (m_val in c(20, 100)) {
    for (rho_val in c(0, 0.1, 0.3)) {
      # Zoom the y-axis for rho = 0 so small-G CR1 vs CR3 differences are visible.
      ylim_cur <- if (rho_val == 0) c(0, 0.20) else c(0, 0.80)
      plot(
        NA,
        xlim = c(0.6, 4.4),
        ylim = ylim_cur,
        xaxt = "n",
        xlab = "",
        ylab = if (rho_val == 0) "Rejection rate" else "",
        main = bquote(m == .(m_val) * ";" ~ rho == .(rho_val))
      )
      axis(1, at = 1:4, labels = c(10, 20, 50, 100))
      abline(h = 0.05, lty = 2, col = "gray55")

      for (j in seq_along(methods)) {
        d <- summary_df[
          summary_df$m == m_val &
            summary_df$rho == rho_val &
            summary_df$method == methods[j],
        ]
        d <- d[order(d$G), ]
        xpos <- seq_len(nrow(d)) + (j - 2.5) * 0.08
        lines(xpos, d$rejection, col = colors[j], lty = ltys[j], lwd = 1.3)
        arrows(
          xpos, d$rejection_lo, xpos, d$rejection_hi,
          angle = 90, code = 3, length = 0.022, col = colors[j]
        )
        points(xpos, d$rejection, pch = pchs[j], col = colors[j], cex = 0.95)
      }
    }
  }

  mtext("Number of regions (G)", side = 1, outer = TRUE, line = 0.4, cex = 0.9)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  legend(
    "bottom",
    legend = methods,
    col = colors,
    pch = pchs,
    lty = ltys,
    lwd = 1.3,
    horiz = TRUE,
    bty = "n",
    cex = 0.9,
    inset = 0.01
  )
}

if (!isTRUE(getOption("skip_figure_export"))) {
  s <- read.csv("results/summary.csv", stringsAsFactors = FALSE)
  methods <- c("OLS", "HC3", "CR1", "CR3")

  pdf("results/rejection_rates.pdf", width = 7.4, height = 4.4, family = "serif")
  plot_rejection_rates(s)
  dev.off()

  width_table <- reshape(
    s[s$rho == 0.3, c("G", "m", "method", "mean_width")],
    idvar = c("G", "m"), timevar = "method", direction = "wide"
  )
  width_table <- width_table[order(width_table$G, width_table$m), ]
  width_table <- width_table[, c("G", "m", paste0("mean_width.", methods))]
  write.csv(width_table, "results/width_table.csv", row.names = FALSE)
}
