# src/plots.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

plot_by_n <- function(csv = "output/results.csv", out_dir = "plots") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  df <- readr::read_csv(csv, show_col_types = FALSE)
  
  for (vv in sort(unique(df$n))) {
    d <- df %>% filter(n == vv) %>% arrange(side_length)
    p <- ggplot(d, aes(x = side_length, y = k_hat)) +
      geom_point() + geom_line() +
      geom_hline(yintercept = vv, linetype = "dashed") +
      scale_x_reverse() +  # L 从大到小
      scale_y_continuous(breaks = seq(0, max(df$k_hat, df$n), by = 1)) +
      labs(
        title = paste("Estimated #clusters vs side_length (n =", vv, ")"),
        x = "side_length L (distance of cluster centers from origin)",
        y = "Estimated #clusters (Gap)"
      ) +
      theme_minimal(base_size = 12)
    ggsave(filename = file.path(out_dir, paste0("n", vv, ".png")),
           plot = p, width = 7, height = 4.5, dpi = 150)
  }
}