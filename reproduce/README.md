# Reproducing the manuscript

Simulations, analyses, tables and figures of Nielsen et al., *Forensic likelihood ratios for shotgun sequencing data from DNA mixtures*. Run all steps from this directory.

Software: `environment.yml` (conda), [ped-sim](https://github.com/williamslab/ped-sim), and DNAMIXTURE at commit `940788e` of this repository, the version the manuscript's results were computed with. `run_all.sh` builds it in `ext/dnamixture-940788e/`; later versions of DNAMIXTURE give the same likelihoods but a different output format, which the scripts here do not read. Simulation helpers come from [GeoGenetics/forensic-mixture-simulations](https://github.com/GeoGenetics/forensic-mixture-simulations) at commit `644f20e`, cloned and patched by `run_all.sh`.

## 1. Simulations

```bash
./run_all.sh --prepare                 # 1000 Genomes Phase 3 inputs -> data/
PED_SIM=/path/to/ped-sim ./run_all.sh  # marker sets -> results/<set>/jsons/, results/<set>/results.tsv
./run_all.sh --small                   # optional: chr21-22, few replicates
```

Sets: `contam_models`, `family`, `populations`, `error`, `depth_snps`, `ld`, `chi`, `contam_ancestry` (workflows in `workflows/`).

## 2. Likelihood ratios

```bash
python3 analysis/make_tasks.py results > tasks.txt          # 232,842 DNAMIXTURE runs
analysis/run_tasks.sh tasks.txt 1 $(wc -l < tasks.txt)     # or split into line ranges across a cluster
```

Each line of `tasks.txt` is an output file followed by its DNAMIXTURE arguments. Outputs: `results_fixed/` (L<sub>0</sub>, L<sub>S</sub> at θ = 0; populations set at θ > 0; L<sub>P</sub>, L<sub>C<sub>k</sub></sub>), `results/l5/` and `results/l5_populations/` (L<sub>U</sub>), `results/l2t_fixed/` (L<sub>S</sub> at θ > 0).

## 3. Table

```bash
python3 tables/build_table.py . results_fixed results/l2t_fixed tables   # -> tables/procedures_v7.tsv
```

One row per tested individual and mixture; columns `L0_t`, `LS_t`, `LU_t` (profiled over the model for U), `LUg_t` (L<sub>U</sub> with the sibling requirement), for θ = t.

## 4. Figures

```bash
cd figures
python3 make_tables.py && python3 make_fig3_data.py
for f in fig2_contamination_models fig3_relationship_classes fig4_populations fig5_error \
         fig6_depth_snps fig7_ld fig8_tradeoff figSI_other figSI_fractions; do Rscript $f.R; done
```

| Figure | Script | Set |
|---|---|---|
| 2, SI 1 | `fig2_contamination_models.R`, `figSI_fractions.R` | contam_models |
| 3, SI 3, SI 9 | `fig3_relationship_classes.R`, `figSI_other.R` | family |
| 4, SI 10 | `fig4_populations.R`, `figSI_other.R` | populations |
| 5, SI 4 | `fig5_error.R` | error |
| 6, SI 5–7 | `fig6_depth_snps.R` | depth_snps |
| 7 | `fig7_ld.R` | ld |
| 8, SI 8 | `fig8_tradeoff.R` (plotted values in `fig8_tradeoff_points.tsv`) | populations, depth_snps |
| SI 2 | `figSI_other.R` | chi |
| SI 11 | `figSI_other.R` | contam_ancestry |
