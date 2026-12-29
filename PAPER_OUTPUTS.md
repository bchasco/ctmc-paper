# What the paper needs, and where it comes from

Made 2026-12-28 from `Revised general model_EWedits_BCedits.docx`. Old scripts are on the `wenatchee` branch of ctmcmr
(`experiments/wenatchee/`, `experiments/sim_paper/`).

- **here**: made by this project
- **to move**: the script has to be written here
- **stored**: the old results are kept, so the figure can be redrawn without rerunning the simulations

## Case study

| Output | Shows | Old script | Status |
|---|---|---|---|
| Table 7 | K, -log L, dAIC, dQAIC, Belsley number | table_models.R | here, except the Belsley number; every number as in the paper |
| Figure 7 | CJS + yr against CTMC + yr | plot_cjs_ctmc.R | here; **the figure in the paper is from the old ten-year data** |
| Figure 1 | map | plot_map.R | to move |
| Figure 2 | responses to flow, date and spill | demo_ctmc_mcj.R | to move |
| Figure 3 | estimates, all four models | fig_estimates.R | to move |
| Overdispersion (7.12) and p-values | 200 simulated data sets per model | ppc_sim.R, ppc_sim_counts.R | to move |
| Figure 4 | travel time by day | ppc_sim_plot.R | to move |
| Figure 5 | daily counts | ppc_sim_counts.R | to move |
| Figure 6 | colony tags and adults | ppc_sim_counts.R | to move |
| Figure S14 | recovery, 25 data sets | sim_from_fit.R | to move |
| Figure S15 | travel time by entry period | plot_travel_time.R | to move |

Figures 4 to 6, S14, the overdispersion factor and the p-values all need one thing: a function that simulates the fish from a fit.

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

## Text to fix

1. **CTMC + yr.** Predation is now limited to 15 March to 1 August in all three CTMC models. The case-study methods and Table 6
   give the limit only for the last two. On the real data this changes nothing that is reported: -log L moves by 0.0007 (12,580.3) and dQAIC stays 46.0.
2. **Figure 7** must be replaced. It shows about ten years of detection estimates and survival of 0.84 to 0.88; Figure 3 has
   JDJ to BOJ survival near 0.65. The caption's "constant (blue)" model is no longer in the paper.
3. **Colony surveys.** Text and Table 5 say surveys in years 0 to 2. The models have six (years 0 to 5), with no tags found after year 2.
4. **Experiment 3 counts.** "Of 800 replicates, 9 could not be fitted" and "25 of the remaining 2,382 fits" do not agree:
   2,382 fits is 1,191 replicates x 2 steps, from the 1,200 that included the design since dropped. exp3p_numbers.R gives the right ones.
5. **Figure numbers in the results.** Daily travel time is Figure 4 (text: 5), the daily peaks are Figure 5 (text: 6), and
   experiment 1b is Figure S5 (text: S3).
6. **Figure 5 caption** says 500 data sets; the methods say 200. "size = number of fish" does not apply to it.
7. **Code availability** points to experiments/wenatchee/demo_ctmc_mcj.R in ctmcmr; it should point to this repository.
8. **Experiment 4 sample size.** The paper and exp4_survey.R say 10,000; run_all.R sets 5,000. Check the stored results.
