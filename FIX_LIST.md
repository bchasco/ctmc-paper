# Running list of things to fix

Kept while the paper's code moves here; to be fixed together at the end. New items go at the bottom and keep their number.
Draft checked: `Revised general model_EWedits_BCedits.docx`, 28 December 2026.

**Status:** open = nothing done; decide = needs a choice first; code done = the new scripts are right, the paper still has to follow.

## A. Affects results or figures

| # | Where | Problem | Fix | Status |
|---|---|---|---|---|
| 1 | Figure 7 | The figure is from the old ten-year data, not 2015 and 2016. The caption also describes a "constant (blue)" model that is no longer in the paper. | Use `figures/Figure_7.png` (intervals: SE x sqrt(c-hat), as in Figure 3); rewrite the caption and say so there. | code done |
| 2 | Figures 4 to 6, c-hat, predictive p-values, "113 of 116" days | The old simulator dropped the Bonneville detection of a fish seen at both dams on the same day. | Replace the figures and numbers with those from `wenatchee_figures.R`. If c-hat changes, so do dQAIC in Table 7 and every interval that uses it (Figures 2 and 3, SEs in the results). | code done; first real-data run gives c-hat 6.86 (paper 7.12), final run after item 3 |
| 3 | Methods, predictive checks | The text says the SEs used to draw parameters were multiplied by the square root of c-hat. The new script now does this. The saved `run_paper_case.R` does not (`ps_chat <- 1`), but the paper's figures may come from another run (500 data sets). `readRDS("results/wenatchee/ppc_sim_Y12h.rds")$chat` in ctmcmr says which: 1 = not scaled, about 7.1 = scaled. | Text stays. Replace Figures 4 to 6 and the p-values with the new ones. | code done; check the old file |
| 4 | Experiment 3, results | "Of 800 replicates, 9 could not be fitted" and "25 of the remaining 2,382 fits" count the design that was dropped. | Stored results for the two designs in the paper: 800 data sets, **5** could not be fitted; **14 of the remaining 1,590** fits did not converge (6 hourly, 8 weekly), all with rho = 0.1 and g = 0.5. Check the other numbers in the paragraph too. | open; numbers known |
| 5 | Experiment 4 | `run_all.R` said 5,000 fish, the paper 10,000. | The sample size is right: the stored results are reproduced with 10,000 fish. But they have 100 data sets per cell, and the Figure S11 caption says 25: correct it there and wherever else Experiment 4 says 25. | open; text only |

## B. Text and tables only

| # | Where | Problem | Fix | Status |
|---|---|---|---|---|
| 6 | Case-study methods, Table 6 | Predation in CTMC + yr is now limited to 15 March to 1 August, like the other two models. The text gives the limit only for those two. | Add it to CTMC + yr. No reported number changes. | code done |
| 7 | Case-study methods, Table 5 | Colony surveys are described as years 0 to 2. The models have six surveys, years 0 to 5; no tags were found after year 2. | Say six surveys. | open |
| 8 | Case-study results | Wrong figure numbers: daily travel time is Figure 4 (text: 5); daily peaks are Figure 5 (text: 6). | Correct them. | open |
| 9 | Experiment 1b, results | Cites Figure S3; its figure is S5. | Correct it. | open |
| 10 | Figure 5 caption; methods; Figure 4 caption | The number of simulated data sets differs: 500 in the Figure 5 caption, 200 in the methods and the Figure 4 caption. "size = number of fish" does not apply to Figure 5. | Use one number throughout (`n_sims` in `wenatchee_figures.R`, now 200). | open |
| 11 | Code availability | Points to `experiments/wenatchee/demo_ctmc_mcj.R` in ctmcmr. | Point to this repository. | open |
| 12 | Captions of the coverage figures, Experiment 1 (S3, S4) | They mention box and whisker plots, which these figures do not have (also Eric's comment). | Correct them. | open |
| 14 | Case-study results, numbers from the simulations | The new runs give slightly different numbers. Predictive p-values: colony tags 0.84 (text: 0.89), adults 0.88 (0.89), colony tags under CTMC + yr 0.025 (text: < 0.005), BOJ daily 0.005 (text: < 0.005). Recovery: relative bias is above 3% for four of the 16 quantities, all below 4% (text: all but two below 3%), and coverage is 88-100% (text: 92-100%). | Update from `tables/check_predictive_p.csv` and `tables/Figure_S14_data.csv` after the final run. | open |
| 15 | Table 4, replicates | Experiments 4 and 5 are the wrong way round (4: 25, 5: 100). For 25 states, Experiment 2 has 3 data sets, not 10. Experiment 3 does not list the fast share of the covariate, so its 16 cells cannot be counted from the table. | Experiment 4: 100. Experiment 5: 25. Experiment 2: 10 (4 states), 3 (25 states). Experiment 3: add "fast share 10%; 50%", and keep 50 per cell (16 cells x 50 = 800 data sets, x 2 steps = 1,600 fits). | open |

## C. Code

| # | Where | Problem | Fix | Status |
|---|---|---|---|---|
| 13 | `wenatchee_models.R` | c-hat (7.118256) is typed in from the old run. | Update it once item 2 is settled, then rerun Table 7 and the figures. | open |

## How c-hat is used in each figure

Rule: every interval that comes from the standard errors of a fit to the real data uses SE x sqrt(c-hat).

| Figure | Interval | c-hat |
|---|---|---|
| 2, 3, 7 | 95% interval of the estimates | SE x sqrt(c-hat) |
| 4, 5, 6 | range of simulated data sets | parameters drawn with SE x sqrt(c-hat); the fish themselves are simulated as independent |
| S14 | none; estimates from simulated data | not used: simulated fish are independent, so c-hat is 1 for them |
| S15 | chance spread of the counts at the estimates (Poisson) | not used: no standard errors in it |

c-hat itself is estimated from data sets simulated at the estimates, with no parameter draws.

Notation, citations and earlier proofreading points are in the project doc `claude/paper_review_checklist.md`.
