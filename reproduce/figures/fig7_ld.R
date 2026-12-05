# Figure 7: linkage disequilibrium, L_U.
source("common.R")
df <- tab("ld") %>%
  mutate(vcf_type = recode(vcf_type, original = "No LD Pruning", nold = "LD Pruned"),
         suspect = recode(suspect, HG00100 = "True Contributor", HG00260 = "Non-Contributor")) %>%
  filter(vcf_type %in% c("No LD Pruning", "LD Pruned") & window <= 500000)
p <- ggplot(df, aes(x = as.factor(window), y = LU_0, color = suspect)) + geom_boxplot() +
  facet_wrap(~vcf_type) + ylog() +
  labs(x = "Window Size (bp)", y = LAB$LU, color = "Tested person Q") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p, "fig7_ld.pdf", 7, 5)
