# Figure 2: contamination models. Rows = L_0, L_U; columns = how the unknown DNA U was generated; boxes = how U
# was analysed: single-individual model imposed, population model imposed, or profiled over both (the
# definition used in every other figure).
source("common.R")
cols <- c(wes_palette("IsleofDogs1")[1:2], "#0072B2")
df <- tab("contam_models") %>%
  select(contam_type, killer_contribution, L0_pop_0, L0_ind_0, L0_prof_0 = L0_0, LU_pop_0, LU_ind_0, LU_prof_0 = LU_0) %>%
  pivot_longer(-c(contam_type, killer_contribution), names_to = c("statistic", "model_type"),
               names_pattern = "(L0|LU)_(pop|ind|prof)_0") %>%
  mutate(contam_type = recode(contam_type, individual = "Unknown DNA from a single individual",
                              population = "Unknown DNA from the population"),
         model_type = factor(recode(model_type, ind = "Single individual (imposed)", pop = "Population (imposed)",
                                     prof = "Profiled over both"),
                              levels = c("Single individual (imposed)", "Population (imposed)", "Profiled over both")),
         statistic = factor(statistic, levels = c("L0", "LU"), labels = c("log~L[0]", "log~L[U]")))

p <- ggplot(df, aes(x = as.factor(killer_contribution), y = value, fill = model_type, color = model_type)) +
  geom_boxplot(alpha = 0.6, outlier.size = 0.5) +
  facet_grid(statistic ~ contam_type, labeller = labeller(statistic = label_parsed)) +
  scale_fill_manual(values = cols) + scale_color_manual(values = cols, guide = "none") +
  scale_x_discrete(labels = function(x) paste0(x, "%")) +
  ylog() +
  geom_hline(yintercept = 1.355, linewidth = 0.3, colour = "grey40", linetype = "dashed") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", strip.text = element_text(size = 11)) +
  labs(x = "Contribution from Q", y = "Log likelihood ratio", fill = "Analysis of the unknown contributor")
save_fig(p, "fig2_contamination_models.pdf", 9, 7.5)
