# Figure 4: allele-frequency panel and population structure. A = L_0, B = L_U, C = L_U gated by L_S.
# Columns: three groups of non-contributor tests plus the true contributor:
#   panel mismatched  = panel is not the candidate's own continental panel (incl. the all-population panel)
#   matched, AFR      = AFR candidates analysed with the AFR panel
#   matched, non-AFR  = non-AFR candidates analysed with their own continental panel
# SI variant: theta panels (figSI_other.R).
source("common.R")
meta <- read_tsv("../ext/forensic-mixture-simulations/metadata/1000g.metadata.tsv")
colnames(meta) <- gsub(" ", "_", colnames(meta))
meta <- meta %>% filter(grepl("phase 1", Data_collections)) %>% select(Sample_name, Superpopulation_code)

af_labels <- c(AF = "Global", AFR_AF = "AFR", AMR_AF = "AMR", EAS_AF = "EAS", EUR_AF = "EUR")
GROUPS <- c("Panel mismatched\nto candidate", "Matched,\nAFR\ncandidates", "Matched,\nnon-AFR\ncandidates",
            "True\ncontributor")
pop_df <- function() {
  tab("populations") %>% inner_join(meta, by = c("suspect" = "Sample_name")) %>%
    mutate(matched = af == paste0(Superpopulation_code, "_AF"),
           group = case_when(suspect == killer ~ GROUPS[4],
                             !matched ~ GROUPS[1],
                             Superpopulation_code == "AFR" ~ GROUPS[2],
                             TRUE ~ GROUPS[3]),
           group = factor(group, levels = GROUPS),
           af = factor(af_labels[af], levels = af_labels))
}
cols <- c("black", wes_palette("AsteroidCity1"))
pop_panel <- function(data, ycol, ylab) {
  ggplot(data, aes(x = Superpopulation_code, y = .data[[ycol]], color = af, fill = af)) +
    scale_color_manual(values = cols, drop = FALSE) + scale_fill_manual(values = cols, drop = FALSE) +
    geom_boxplot(alpha = 0.6) +
    geom_hline(yintercept = 1.355, linewidth = 0.3, colour = "grey40", linetype = "dashed") +
    facet_grid(cols = vars(group), scales = "free_x", space = "free") +
    labs(x = "Superpopulation of candidate tested (Q)", y = ylab,
         color = "Allele Frequency Panel", fill = "Allele Frequency Panel") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom",
          strip.text = element_text(size = 8)) +
    ylog()
}
if (sys.nframe() == 0) {
  d <- pop_df()
  p <- pop_panel(d, "L0_0", LAB$L0) / pop_panel(d, "LU_0", LAB$LU) / pop_panel(d, "LUg_0", LAB$LUg) +
    plot_annotation(tag_levels = "A") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_fig(p, "fig4_populations.pdf", 8, 12)
}
