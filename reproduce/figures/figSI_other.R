# Supplementary figures: null distribution (L_0, L_U), relatives at theta > 0, populations at theta > 0,
# contaminant ancestry (L_0, L_U, gated L_U).
source("common.R")

# ---- null distribution (chi set), profiled statistics
chi <- tab("chi"); eps <- 1e-6
nullp <- function(col, lab) {
  x <- 2 * chi[[col]]; pos <- sort(x[x > eps])
  qq <- tibble(theoretical = qchisq((seq_along(pos) - 0.5) / length(pos), df = 1), observed = pos)
  pA <- ggplot(qq, aes(theoretical, observed)) + geom_point(size = 1, alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    labs(x = expression("Theoretical quantiles of" ~ chi[1]^2),
         y = bquote("Observed quantiles of" ~ 2 %.% log ~ .(lab) ~ "(positive part)")) + theme_bw(base_size = 11)
  grid <- seq(0, max(x), length.out = 400)
  cdf <- tibble(q = rep(grid, 2), cdf = c(ecdf(x)(grid), 0.5 + 0.5 * pchisq(grid, df = 1)),
                which = rep(c("Observed", "50:50 mixture"), each = length(grid)))
  pB <- ggplot(cdf, aes(q, cdf, color = which, linetype = which)) + geom_line(linewidth = 0.8) +
    geom_vline(xintercept = 2.71, linewidth = 0.3, colour = "grey40") +
    scale_color_manual(values = c("black", "#D55E00")) +
    labs(x = bquote(2 %.% log ~ .(lab)), y = "Cumulative probability", color = NULL, linetype = NULL,
         subtitle = sprintf("P(2 log LR > 2.71) = %.3f", mean(x > 2.71))) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
  list(pA, pB)
}
a <- nullp("L0_0", quote(L[0])); b <- nullp("LU_0", quote(L[U]))
save_fig((a[[1]] | a[[2]]) / (b[[1]] | b[[2]]) + plot_annotation(tag_levels = "A"),
         "SI/figSI_null_distribution.pdf", 9, 8.5)

# ---- relatives at theta 0.03 and 0.1, L_U profiled
rel <- read_csv("../metadata/relationships.csv", show_col_types = FALSE)
lv <- c("Self", "Parent", "Child", "Sibling", "Grandparent", "Grandchild", "Uncle/Aunt", "Nephew/Niece",
        "Great-Grandparent", "Great-Grandchild", "Great-Uncle/Aunt", "Great-Nephew/Niece", "First_Cousin",
        "Great-Great-Grandparent", "Great-Great-Grandchild", "Great-Great-Uncle/Aunt", "Great-Great-Nephew/Niece",
        "First_Cousin_1R", "Second_Cousin", "Second_Cousin_1R", "Second_Cousin_2R", "Third_Cousin", "Unrelated")
fam <- tab("family") %>% inner_join(rel, by = "suspect") %>% mutate(relation = factor(relation, levels = lv))
pal <- wes_palette("Zissou1", length(unique(fam$relation)), type = "continuous")
relp <- function(col, ylab) {
  ggplot(fam, aes(relation, .data[[col]])) + geom_boxplot(aes(fill = relation, color = relation), alpha = 0.6) +
    scale_fill_manual(values = pal) + scale_color_manual(values = pal) +
    labs(x = "Relationship to True Contributor", y = ylab) + theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") + ylog()
}
save_fig(relp("LU_0.03", lab_theta("LU", "0.03")) / relp("LU_0.1", lab_theta("LU", "0.1")) +
           plot_annotation(tag_levels = "A"), "SI/figSI_relatives_theta.pdf", 7, 9)

# ---- populations at theta > 0 (same layout as Figure 5)
source("fig4_populations.R")
d <- pop_df()
p <- pop_panel(d, "LU_0.03", lab_theta("LU", "0.03")) / pop_panel(d, "LU_0.1", lab_theta("LU", "0.1")) /
  pop_panel(d, "LUg_0.03", lab_theta("LUg", "0.03")) +
  plot_annotation(tag_levels = "A") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p, "SI/figSI_populations_theta.pdf", 8, 12)

# ---- contaminant ancestry, A = L_0, B = L_U, C = gated L_U
cols <- c(wes_palette("IsleofDogs1"))
ca <- tab("contam_ancestry") %>%
  mutate(source = factor(sub("^pop_", "", source), levels = c("EUR", "AFR", "AMR", "EAS", "SAS")),
         role = recode(role, contributor = "True Contributor", noncontributor = "Non-Contributor"))
cap <- function(col, ylab) {
  ggplot(ca, aes(as.factor(killer_contribution), .data[[col]], fill = role, color = role)) +
    geom_boxplot(alpha = 0.6) + facet_wrap(~source, nrow = 1, labeller = labeller(source = function(x) paste("Unknown DNA from", x))) +
    scale_fill_manual(values = cols) + scale_color_manual(values = cols, guide = "none") +
    scale_x_discrete(labels = function(x) paste0(x, "%")) + ylog() + theme_bw(base_size = 12) +
    theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Contribution from Q", y = ylab, fill = "Tested person Q")
}
save_fig(cap("L0_0", LAB$L0) / cap("LU_0", LAB$LU) / cap("LUg_0", LAB$LUg) + plot_annotation(tag_levels = "A") +
           plot_layout(guides = "collect") & theme(legend.position = "bottom"),
         "SI/figSI_contam_ancestry.pdf", 10, 13)
