# Changes (December 2026)

Programs checked against the manuscript submitted to the Journal of Applied
Statistics. All tables of the paper (Tables 1, 2 and 5, and Tables S1 to S8)
and the numbers quoted in the text are reproduced by the programs below.

## Corrections

- `functions.R` (`summarize_finite`): the mean squared error ratio of the
  successful fits ("FS" in Tables 2, S1 and S3) is now computed on the
  replicates in which both methods succeeded, as stated in the paper. The
  previous version used the successful fits of each method separately, which
  gave different values for n = 50 (for example 0.69 instead of 0.89 for
  m = 3 and (e1, e2) = (0.05, 0.05)). The "All" summaries keep every finite
  estimate of both methods, including the SM fits with separation.
- `Supp_S3_e_estimators.R`: the coverage of the Wald intervals of the moment
  estimators (Table S7) is now computed on the replicates with moment
  estimates, excluding those in which the EM fallback was used, as stated in
  the caption. This changes three entries of the previous output, all with
  m = 5. The program also prints the number of EM replicates with standard
  errors (112 of 711).

## Additions

- `Section5_lens.R`: produces Table 5 (estimates, odds ratios, intervals and
  p-values of the SM, the SM fitted to the unanimous units and the FLA), the
  sandwich standard errors, the deviance test of the interaction, Section S5
  and Table S8.
- `Section4_2_analytical.R`: prints the numbers of Section 4.6 (n = 500, 1000
  and 2000 with a1, a2 <= 0.03), the misclassification rates at which a1 = a2
  = 0.03, the mean squared error ratios of the intercept and the comparison
  with the case without misclassification. Figure 1 has lower panels.
- `Section4_3_finite_sample.R`: prints the scenarios with SM fits with
  separation.
- `Supp_S3_e_estimators.R`: prints the limit of the intuitive estimator of
  Section S3 (0.082 and 0.144).

- `sm_fit.R` (`moment_e`): optional argument `group` for a fixed design, in
  which the covariance of the factorial moments is the pooled within-pattern
  covariance (Section S1); `Section5_lens.R` uses it for the four groups of the
  lens data (standard error of e2: 0.0286 instead of 0.0285).

## Numbering

Table and section numbers in the programs, the output files and `README.md`
follow the submitted manuscript: Tables S4 and S5 (Section 4.4,
`results/tableS4.csv` and `results/tableS5.csv`), Table S6 (Section 4.5),
Table S7 (Section S3), Table 5 and Table S8 (Section 5); the lens data are in
Table 4.
