# Figure 6: depth x number of SNPs (1x/5x/50x, 100/1,000/25,000 SNPs; K fraction 0.1).
# A = L_U, B = L_U gated by L_S. SI: L_0, gated L_U at theta 0.03 and 0.1 (figSI_depth_snps_*).
source("common.R")
df <- tab("depth_snps") %>%
  mutate(suspect = if_else(suspect == "HG00100", "True Contributor", "Non-Contributor")) %>% filter(v == 0.1)
fl <- labeller(coverage = function(x) paste0(x, "× depth"),
               n_snps = function(x) paste0(format(as.integer(x), big.mark = ","), " SNPs"))
panel <- function(col, ylab, d = df) {
  d %>% filter(coverage %in% c(1, 5, 50), n_snps %in% c(100, 1000, 25000)) %>%
    ggplot(aes(x = as.factor(k), y = .data[[col]], color = suspect)) + geom_boxplot() +
    facet_grid(rows = vars(n_snps), cols = vars(coverage), labeller = fl) +
    ylog() + labs(x = "Proportion of Contributor's DNA", y = ylab, color = "Tested person Q") +
    theme_bw(base_size = 12) + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
}
p <- panel("LU_0", LAB$LU) / panel("LUg_0", LAB$LUg) + plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p, "fig6_depth_snps.pdf", 9, 14)
save_fig(panel("L0_0", LAB$L0), "SI/figSI_depth_snps_L0.pdf", 9, 7.5)
for (t in c("0.03", "0.1")) {
  col <- paste0("LUg_", t)
  miss <- sum(is.na(df[[col]]))
  if (miss > 0) { cat("SKIP gated theta", t, ":", miss, "missing values\n"); next }
  save_fig(panel(col, lab_theta("LUg", t)), paste0("SI/figSI_depth_snps_gated_theta", t, ".pdf"), 9, 7.5)
}
