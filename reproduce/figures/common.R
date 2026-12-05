# Shared setup for the figure scripts. Run every script from reproduce/figures/.
# Inputs: tab/<set>/results.tsv (make_tables.py). All statistics natural log, theta 0 and
# profiled over the model for the unknown contributor U unless the label says otherwise.
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(readr); library(stringr)
                  library(tibble); library(wesanderson); library(patchwork)})
options(readr.show_col_types = FALSE)
dir.create("SI", showWarnings = FALSE)

tab <- function(s) read_tsv(file.path("tab", s, "results.tsv"))

BRK <- c(-10000, -1000, -100, -10, 0, 10, 100, 1000, 10000)
ylog <- function(breaks = BRK) scale_y_continuous(trans = scales::pseudo_log_trans(base = 10), breaks = breaks)

# y-axis labels (plotmath)
LAB <- list(
  L0   = quote(log ~ L[0]),
  LU   = quote(log ~ L[U]),
  LUg  = quote(log ~ L[U] ~ "with sibling requirement"),
  LS   = quote(log ~ L[S])
)
lab_theta <- function(key, t) bquote(.(LAB[[key]]) * "," ~ theta == .(t))

save_fig <- function(p, file, w, h) {
  ggsave(file, p, width = w, height = h, units = "in", device = cairo_pdf)
  ggsave(sub("\\.pdf$", "_preview.png", file), p, width = w, height = h, units = "in", dpi = 110)
  cat("written", file, "\n")
}
