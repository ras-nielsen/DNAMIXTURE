# Supplementary figure: estimated mixture fractions in the simulations of Figure 2 (unknown-DNA model).
# Estimates are the maximum-likelihood fractions under the numerator of L_0 (Q, K and U), read from
# ../results/contam_models/results.tsv (test L1; model1_f1 = fraction from Q, model1_f2 = fraction from K).
# "Profiled over both" = estimates under the model for U with the higher numerator log likelihood.
# True fractions: Q = k, K = (1 - k)/2, U = (1 - k)/2.
source("common.R")
cols <- c(wes_palette("IsleofDogs1")[1:2], "#0072B2")
d <- read_tsv("../results/contam_models/results.tsv") %>% filter(test == "L1") %>%
  select(contam_type, rep, killer_contribution, model_type, ll = model1_loglik, Q = model1_f1, K = model1_f2)
prof <- d %>% group_by(contam_type, rep, killer_contribution) %>% slice_max(ll, n = 1, with_ties = FALSE) %>%
  ungroup() %>% mutate(model_type = "profiled")
df <- bind_rows(d, prof) %>% pivot_longer(c(Q, K), names_to = "component", values_to = "estimate") %>%
  mutate(contam_type = recode(contam_type, individual = "Unknown DNA from a single individual",
                              population = "Unknown DNA from the population"),
         model_type = factor(recode(model_type, individual = "Single individual (imposed)",
                                    population = "Population (imposed)", profiled = "Profiled over both"),
                             levels = c("Single individual (imposed)", "Population (imposed)", "Profiled over both")),
         component = factor(component, levels = c("Q", "K"),
                            labels = c("Fraction of DNA from Q", "Fraction of DNA from K")),
         x = factor(killer_contribution, levels = c(0, 1, 5, 10, 20, 30, 40, 50)))
truth <- expand_grid(killer_contribution = c(0, 1, 5, 10, 20, 30, 40, 50),
                     contam_type = unique(df$contam_type), component = levels(df$component)) %>%
  mutate(x = factor(killer_contribution, levels = c(0, 1, 5, 10, 20, 30, 40, 50)),
         component = factor(component, levels = levels(df$component)),
         true = ifelse(component == "Fraction of DNA from Q", killer_contribution / 100,
                       (1 - killer_contribution / 100) / 2))
p <- ggplot(df, aes(x = x, y = estimate)) +
  geom_boxplot(aes(fill = model_type, color = model_type), alpha = 0.6, outlier.size = 0.5) +
  geom_errorbar(data = truth, aes(y = true, ymin = true, ymax = true), width = 0.9, linetype = "dashed",
                linewidth = 0.4, colour = "black") +
  facet_grid(component ~ contam_type) +
  scale_fill_manual(values = cols) + scale_color_manual(values = cols, guide = "none") +
  scale_x_discrete(labels = function(x) paste0(x, "%")) +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", strip.text = element_text(size = 11)) +
  labs(x = "Contribution from Q", y = "Estimated fraction", fill = "Analysis of the unknown contributor")
save_fig(p, "SI/figSI_fractions.pdf", 9, 7.5)
