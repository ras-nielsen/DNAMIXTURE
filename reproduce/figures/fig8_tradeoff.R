# Figure 8: false support vs detection, one point per procedure.
#   x = % of non-contributors with support (ln LR > 1.355) in the populations set, panel mismatched
#       to the candidate (n = 164; Figure 4, first column)
#   y = % of contributors with support in the depth x SNPs set, low-information conditions
#       (<= 1,000 SNPs or <= 2x coverage; n = 3,600)
# SI version: x = % of depth x SNPs non-contributors with support (n = 7,000).
# Points need complete values on both axes; incomplete procedures are skipped and listed.
# Source: ../tables/procedures_v7.tsv. Writes fig8_tradeoff_points.tsv with the plotted numbers.
source("common.R")
T <- 1.355
d <- read_tsv("../tables/procedures_v7.tsv", guess_max = 20000)
pop <- d$set == "populations"
matched <- pop & d$cond1 == paste0(d$cond2, "_AF")
dep <- d$set == "depth_snps"
cov <- as.numeric(str_match(d$cond1, "^(\\d+)x_")[, 2])
ns <- as.numeric(str_match(d$cond1, "_(\\d+)$")[, 2])
SUB <- list(x = pop & !matched & d$truth == "absent",
            xSI = dep & d$truth == "absent",
            y = dep & (ns <= 1000 | cov <= 2) & d$truth == "present")
PROC <- tribble(~col, ~family, ~theta,
  "LU_0", "L[U]", "0", "LU_0.01", "L[U]", "0.01", "LU_0.03", "L[U]", "0.03", "LU_0.1", "L[U]", "0.1",
  "LUg_0", "L[U]~with~sibling~requirement", "0", "LUg_0.01", "L[U]~with~sibling~requirement", "0.01", "LUg_0.03", "L[U]~with~sibling~requirement", "0.03", "LUg_0.1", "L[U]~with~sibling~requirement", "0.1")
rate <- function(col, sub) { v <- d[[col]][sub]; if (anyNA(v)) NA_real_ else 100 * mean(v > T) }
pts <- PROC %>% rowwise() %>%
  mutate(x = rate(col, SUB$x), xSI = rate(col, SUB$xSI), y = rate(col, SUB$y),
         n_x = sum(SUB$x), n_xSI = sum(SUB$xSI), n_y = sum(SUB$y)) %>% ungroup()
write_tsv(pts, "fig8_tradeoff_points.tsv")
skip <- pts %>% filter(is.na(x) | is.na(y) | is.na(xSI))
if (nrow(skip)) cat("incomplete (skipped where NA):", paste(skip$col, collapse = ", "), "\n")

draw <- function(xcol, xlab) {
  p <- pts %>% filter(!is.na(.data[[xcol]]), !is.na(y))
  ggplot(p, aes(.data[[xcol]], y, colour = family, shape = family)) +
    geom_path(aes(group = family), linewidth = 0.4, alpha = 0.6) +
    geom_point(size = 3) +
    geom_text(aes(label = paste0("theta == ", theta)), parse = TRUE, size = 3, nudge_y = 0.6,
              show.legend = FALSE, data = p %>% filter(.data[[xcol]] > 0)) +
    geom_text(aes(label = paste0("theta == ", theta)), parse = TRUE, size = 3, hjust = 0,
              nudge_x = 0.015 * max(p[[xcol]]), show.legend = FALSE, data = p %>% filter(.data[[xcol]] == 0)) +
    scale_colour_manual(values = c("#D55E00", "#0072B2"), labels = scales::label_parse()) +
    scale_shape_manual(values = c(16, 17), labels = scales::label_parse()) +
    labs(x = xlab, y = "% of low-information contributors with support", colour = NULL, shape = NULL) +
    theme_bw(base_size = 12) + theme(legend.position = "bottom")
}
save_fig(draw("x", "% of mismatched-panel non-contributors with support"), "fig8_tradeoff.pdf", 7, 6)
save_fig(draw("xSI", "% of depth x SNPs non-contributors with support"), "SI/figSI_tradeoff_depth.pdf", 7, 6)
print(pts %>% select(col, x, xSI, y) %>% mutate(across(c(x, xSI, y), ~ round(.x, 1))))
