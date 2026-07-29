# What exam scores can and cannot prove about unauthorized AI assistance

Analysis code and raw data for Topaz & Bahl (2026), a study of the Brown
ECON 1170 exam-score episode based on the publicly released student-level
scores.

This repository tracks only source: the code and the data it reads. Every
result, table, and figure in the paper is derived from these two things by
running the pipeline below.

> **What this analysis can and cannot do.** It can show that, under stated
> assumptions, the pairing of two exams in one course carried no detectable
> information about the students it was meant to measure. It **cannot**
> identify individual misconduct, produce calibrated per-student
> probabilities, estimate how many students used unauthorized assistance, or
> by itself justify sanctions against any student. See "Ethics note" below.

## Contents

```
code/serrano_data_pipeline.R   the analysis pipeline of record
code/serrano_figures.R         regenerates the four manuscript figures
data/ihe_finishers_scores.csv  the released, anonymized score pairs (n = 59)
```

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
Committee on the Academic Code in May 2026. No other student-level information
exists in the public record; the 27 students who left before the final appear
in no dataset.

## Reproduce

From the project root:

```sh
Rscript -e 'install.packages(c("purrr","furrr","future"))'   # once
Rscript code/serrano_data_pipeline.R   # analysis -> results/
Rscript code/serrano_figures.R         # figures  -> figures/
```

Both scripts resolve `data/`, `results/`, and `figures/` relative to the
working directory, which must be the project root. `results/` and `figures/`
are created by the run and are deliberately untracked.

Fixed seeds throughout; results are independent of the number of workers,
because all randomness is either pre-drawn or uses per-element seed streams.
The run of record took 68.4 minutes on the authors' 23-worker machine; expect
roughly 60–90 minutes on comparable hardware and longer with fewer cores. The
run writes `results/session_info.txt` recording the exact R and package
versions, and `results/results_manifest.csv` marking every output as current
or legacy.

`serrano_figures.R` writes each figure twice: a PNG, and a vector PDF sized to
170 mm with fonts embedded.

## Terminology

The paper describes the two mixture components as **coupled** (both exams
measure the same student, sharing that student's latent ability) and
**decoupled** (the midterm carries no modeled information about the same
student's final). For schema stability across versions, file names, column
headers, and code comments retain historical labels:

| In the code and outputs | In the paper |
|---|---|
| `assisted` | decoupled |
| `unassisted` | coupled |

These are **statistical component labels, never conduct classifications**.
Nothing produced by this code classifies any real student, estimates a count
or share of students, or attributes conduct to anyone.

The mixture weight `q` — and every `q_*` summary built from it — is a
**descriptive index** of the fitted mixture, not a prevalence, a probability
of misconduct, or a share of students. The paper's validation study shows it
is not calibrated as any of those. A few output file names
(`bootstrap_p.csv`, `profile_p.csv`, `profile_p_ci.csv`) retain a historical
`p` for that weight; every column header uses `q` and reserves `p` for
p-values.

## Ethics note

The dataset is public and anonymized. The pipeline writes no derived
per-student output for the real data: no posteriors, no classifications, no
expected counts, and no row-level influence values. Only aggregate summaries
of the leave-one-out analysis are saved. The public raw score pairs
themselves, and rows of simulated classes, are the only row-level data the
code ever writes.

Because the raw score pairs are public, outside linkage by someone with
independent knowledge of particular scores cannot be prevented. That is one
more reason the paper states precisely what the results cannot do.

**Do not modify the pipeline to emit per-student classifications.**

## Citing

Machine-readable metadata is in `CITATION.cff`. Please cite the archived
Zenodo release alongside the article.

## License

Code: MIT. The data file was not created by the authors and is redistributed
for verification; see [`LICENSE`](LICENSE).
