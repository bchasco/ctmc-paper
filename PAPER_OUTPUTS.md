# What the paper needs, and where it comes from

Made 2026-12-28 from `Revised general model_EWedits_BCedits.docx`. Old scripts are on the `wenatchee` branch of ctmcmr
(`experiments/wenatchee/`, `experiments/sim_paper/`).

- **here**: made by this project
- **to move**: the script has to be written here
- **stored**: the old results are kept, so the figure can be redrawn without rerunning the simulations

## Case study: all here

| Output | Shows | Script here | Old script |
|---|---|---|---|
| Table 7, Figure 7 | model comparison; CJS + yr against CTMC + yr | wenatchee_models.R | table_models.R, plot_cjs_ctmc.R |
| Figure 1 | map | map.R | plot_map.R |
| Figure 2 | responses to flow, date and spill | wenatchee_figures.R | demo_ctmc_mcj.R |
| Figure 3 | estimates, all four models | wenatchee_figures.R | fig_estimates.R |
| Figure 4 | travel time by day | wenatchee_figures.R | ppc_sim_plot.R |
| Figure 5 | daily counts | wenatchee_figures.R | ppc_sim_counts.R |
| Figure 6 | colony tags and adults | wenatchee_figures.R | ppc_sim_counts.R |
| Figure S14 | recovery, 25 data sets | wenatchee_recovery.R | sim_from_fit.R |
| Figure S15 | travel time by entry period | wenatchee_figures.R | plot_travel_time.R |
| c-hat, predictive p-values | | wenatchee_figures.R (`tables/check_*.csv`) | ppc_sim.R, ppc_sim_counts.R |

## Simulation experiments

| Output | Experiment | Old script | Status |
|---|---|---|---|
| Figures S1 to S4, Table S1 | 1, recovery | exp1_recovery.R | to move; stored |
| Figure S5 | 1b, detections at step ends | exp1b_endpoint.R | to move; stored |
| Figures S6, S7 | 2, computing time | exp2_computation.R | to move; stored |
| Figure S8 | 3, the covariate | exp3_covariate.R | to move |
| Figures S9, S10 | 3, rates that vary within a step | exp3_forcing_P.R | to move; stored |
| Figures S11, S12 | 4, arrays and a survey | exp4_survey.R | to move; stored |
| Figure S13, Table S2 | 5, CJS as a special case | exp5_cjs.R | to move; stored |

Not in the paper, so not moved: exp3_forcing.R (first version of experiment 3), exp2_vector_check.R, exp4_arrays_check.R,
coverage_by_scale.R.

Problems found along the way are in `FIX_LIST.md`.
