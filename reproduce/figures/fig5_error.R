# Figure 5: sequencing error. A = L_U, B = L_U gated by L_S. SI: L_0 (figSI_error_L0.pdf).
# Error rate 0.316 (Q5) is not shown.
source("common.R")
lv <- c(0.31623, 0.1, 0.03162, 0.01, 0.00316, 0.001, 0.000316, 0.0002, 0.0001, 0)
df <- tab("error") %>%
  mutate(suspect_type = ifelse(grepl("HG00100", suspect), "True Contributor", "Non-Contributor"),
         Q = factor(error, levels = lv, labels = c("Q5", "Q10", "Q15", "Q20", "Q25", "Q30", "Q35", "Q37", "Q40", "Perfect"))) %>%
  filter(Q != "Q5")
panel <- function(col, ylab) {
  ggplot(df, aes(x = Q, y = .data[[col]], color = suspect_type)) + geom_boxplot() +
    labs(x = "Error Rate", y = ylab, color = "Tested person Q") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
    ylog()
}
p <- panel("LU_0", LAB$LU) / panel("LUg_0", LAB$LUg) + plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p, "fig5_error.pdf", 7, 8)
save_fig(panel("L0_0", LAB$L0), "SI/figSI_error_L0.pdf", 7, 4.5)
