# The limits of paired exam scores as evidence of AI use in an economics course

Chad M. Topaz and Utsav Bahl

This repository contains the 59 published pairs of midterm and final scores from a Brown University economics course and the R scripts for the paper. The scores alone cannot establish how a student produced the work.

## What changed since v1.0.0

The two original scripts and the score file are unchanged. Five additional scripts produce the analyses and figures listed below, including the simulations behind Table 4. Generated files stay in the working copy.

## Reproducing the paper

Start in a clean working copy. Keep the repository root as the working directory for every step. Use a fresh R session for each script. Existing outputs with the same names will be replaced.

1. Install the R packages `purrr`, `furrr`, and `future`. The saved session information for the original analysis records R 4.5.3.
2. Run `code/serrano_data_pipeline.R`. Keep the entire `results/` directory, including the simulated replicates. The original run took about 68 minutes on 23 workers. Session information and the output manifest appear in `results/session_info.txt` and `results/results_manifest.csv`.
3. Run `code/serrano_figures.R` to write the original figures to `figures/`. The supplement uses these PDFs for Figures S4.1, S4.3, and S4.4.
4. Run the five scripts below in order. They are in `code/iree/` and write to `submission/iree/tools/author-output/`. They use packages supplied with R.

| Script | Outputs used in the revision |
|---|---|
| `iree_author_checks.R` | `iree_pairing_checks.csv` for Table 2, `iree_validation_threshold_counts.csv` for Table S4.4, and `verification_vs_press.csv` for Table S1.2 |
| `iree_author_benchmark_sds.R` | `iree_mean_matched_recorded_sds.csv` for the score standard deviations in Table 3. Its mean correlations and counts come from `results/null_matched.csv`. |
| `iree_author_feedback_checks.R` | `iree_feedback_recorded_uncertainty.csv`, `iree_feedback_calibration_audit.csv`, and `iree_feedback_fit_audit.csv` |
| `iree_author_feedback_sims.R` | `iree_feedback_comparators.csv` for Tables 4 and S4.5, plus `iree_feedback_pairing_sensitivity.csv` and `iree_feedback_mixed_selection.csv` for sensitivity checks |
| `iree_author_redraw_figures.R` | `observed-pairs.pdf` for Figure 1 and `fig2_gap_distribution.pdf` for Figure S4.2 |

Two filenames occur in more than one directory. For Table S1.2, use `author-output/verification_vs_press.csv`, which uses 10% of each midterm score. The original file in `results/` uses ten points. For Figure S4.2, use `author-output/fig2_gap_distribution.pdf`. Keep both original files in place.

To check Table 4, use the five rows of `iree_feedback_comparators.csv`. In the design with extra final noise, 17 of 2,000 classes met the full-sample Pearson cutoff of 0.061. For the count of 353, the authors restricted both observed and simulated midterms to scores of at least 80 and used the resulting cutoff of 0.224. The script uses the unrounded correlations for both comparisons. Neither count estimates the frequency of misconduct.

## The data

`data/ihe_finishers_scores.csv` holds the midterm and final scores of the 59
students who completed the course, with three columns:

| Column | Meaning |
|---|---|
| `Student` | Anonymous label, `S1`–`S59`, assigned by the original publisher |
| `Midterm Score` | Midterm score, 0–100 |
| `Final Exam Score` | Final exam score, 0–100 |

The file was not created by the authors. It was extracted on 16 July 2026 from
the publicly released interactive chart accompanying Inside Higher Ed's 8 July
2026 report, which presents it as the data submitted to Brown's Standing
Committee on the Academic Code in May 2026. The file contains no score pairs for the 27 students who missed the final.

## Terminology

The scripts retain older component labels so that existing output columns remain comparable.

| Code label | Meaning in the mixture model |
|---|---|
| `assisted` | Independent component with separate score distributions for the two exams |
| `unassisted` | Component in which the two exams draw on a shared proficiency |

The fitted weight `q` describes the independent component. It cannot identify individual conduct or the share of students who used AI. Several historical filenames use `p` for this weight, including `bootstrap_p.csv`, `profile_p.csv`, and `profile_p_ci.csv`.

## Privacy

The publisher assigned labels to the score pairs. Someone who knows a student's scores may still recognize a pair. The analysis reports aggregate results. Do not use the pairs to identify or classify students.

## Citation and license

Please cite the archived release and the article. The citation metadata is in `CITATION.cff`. The MIT license applies to the code in `code/`. The authors did not create the score file. See [LICENSE](LICENSE) for the terms covering the data.
