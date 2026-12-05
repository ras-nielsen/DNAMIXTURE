# Figure 3: relationship classes. Mean +/- SD of the log LR over the tested
# people in each relationship class, for L_0, L_S, L_P, L_{C_k} (k = 1-3) and L_U; theta 0,
# profiled over the U model. SI: zoom on distant relationships.
# Data: fig3_data.tsv (make_fig3_data.py).
source("common.R")
rel <- read_csv("../metadata/relationships.csv", show_col_types = FALSE)
lv <- c("Self", "Parent", "Child", "Sibling", "Grandparent", "Grandchild", "Uncle/Aunt", "Nephew/Niece",
        "Great-Grandparent", "Great-Grandchild", "Great-Uncle/Aunt", "Great-Nephew/Niece", "First_Cousin",
        "Great-Great-Grandparent", "Great-Great-Grandchild", "Great-Great-Uncle/Aunt", "Great-Great-Nephew/Niece",
        "First_Cousin_1R", "Second_Cousin", "Second_Cousin_1R", "Second_Cousin_2R", "Third_Cousin", "Unrelated")
TESTS <- c(L0 = "L[0]", LS = "L[S]", L3 = "L[P]", L4k1 = "L[C[1]]", L4k2 = "L[C[2]]", L4k3 = "L[C[3]]", LU = "L[U]")
df <- read_tsv("fig3_data.tsv") %>% inner_join(rel, by = "suspect") %>%
  mutate(relation = factor(relation, levels = lv), test = factor(test, levels = names(TESTS)))
sum_df <- df %>% filter(relation != "Self") %>% group_by(test, relation) %>%
  summarise(mean_log_LR = mean(value), sd_log_LR = sd(value), n = n(), .groups = "drop") %>%
  mutate(sd_log_LR = ifelse(is.na(sd_log_LR), 0, sd_log_LR))
cols <- wes_palette("Zissou1", length(TESTS), type = "continuous")
base <- function(d) {
  ggplot(d, aes(relation, mean_log_LR, color = test)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_errorbar(aes(ymin = mean_log_LR - sd_log_LR, ymax = mean_log_LR + sd_log_LR), width = 0.2, alpha = 0.7) +
    geom_line(aes(group = test), alpha = 0.6) +
    scale_color_manual(values = cols, breaks = names(TESTS), labels = parse(text = TESTS)) +
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
    labs(x = "Relationship to True Contributor", y = "Log likelihood ratio (mean ± SD)", color = NULL) +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
}
save_fig(base(sum_df) + scale_y_continuous(trans = scales::pseudo_log_trans(base = 10),
                                           breaks = c(-1000, -100, -10, -1, 0, 1, 10, 100, 1000)),
         "fig3_relationship_classes.pdf", 7, 5.5)
far <- c("Second_Cousin", "Second_Cousin_1R", "Second_Cousin_2R", "Unrelated")
save_fig((base(sum_df) + theme(legend.position = "none") + labs(title = "All relationships")) /
           (base(sum_df %>% filter(relation %in% far)) + coord_cartesian(ylim = c(-150, 20)) +
              labs(title = "Zoom on distant relationships")) + plot_annotation(tag_levels = "A"),
         "SI/figSI_relationship_classes_zoom.pdf", 7, 10)
