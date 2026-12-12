# What Predicts FDA Approval from Clinical Trials?

Benjamin Stone, CSE 163 final project. The analysis compares approved
drugs with drugs whose development stopped, using ChEMBL,
ClinicalTrials.gov, SEC EDGAR and the FDA orphan drug list.

## Setup

Install Python 3.10 or later and the libraries:

```
pip install pandas requests matplotlib seaborn scipy openpyxl
```

## Getting the data

1. Export the FDA orphan drug list:
   - Go to https://www.accessdata.fda.gov/scripts/opdlisting/oopd/index.cfm
   - Leave every field blank, choose **All designations** and the
     output format **Download Excel file**, and run the search.
   - If the file downloads as `.xls`, open it in Excel and save it as
     **Excel Workbook (.xlsx)**.
   - Save it as `data/orphan_designations.xlsx` in this folder (create
     the `data` folder if needed).
2. In `download_data.py`, put your name and email in `HEADERS` (the
   SEC asks every script to say who is downloading).
3. Run `python download_data.py`. It downloads every ChEMBL drug that
   reached at least phase 1 (14,659 drugs), their targets and potency
   results, their trials from ClinicalTrials.gov, and SEC R&D data, and
   saves each dataset as a CSV file in `data`.
   - **This takes several hours** (about 2 to 12, depending on how busy
     ChEMBL's servers are); the potency step is the slowest. Run it with
     `caffeinate -i python download_data.py` on a Mac so the computer
     does not sleep.
   - It prints its progress, retries when a server is busy or does not
     answer, and saves potency progress every 100 drug-target pairs. If
     it stops, run the same command again: finished steps are skipped
     and potency continues where it stopped.
   - For a quick test, set `NUM_DRUGS` at the top of the file to a
     smaller number, such as 1000, to download a random sample.

## Reproducing the results

Run these from the project folder, in this order:

1. `python download_data.py` (once, see above)
2. `python eda.py` prints the exploratory data analysis and saves its
   6 plots in `plots/`.
3. `python analysis.py` prints the approval rates and every
   statistical test with its effect size (Cramer's V or rank-biserial
   correlation), saves the tests to `results/test_results.csv`, saves
   the question 1 standardized residuals to
   `results/q1_residuals_drug_type.csv` and
   `results/q1_residuals_target_class.csv`, and saves the three report
   figures in `results/`.
4. `python test_project.py` runs the tests; it prints
   `All tests passed!`.

## Files

- `download_data.py`: downloads the data from the four sources and
  saves it as CSV files in `data/`.
- `process_data.py`: loads the CSV files and joins them into one row
  per drug with its outcome (approved or failed), drug type, target
  class, potency, sponsor type, sponsor R&D and orphan status. Used by
  `eda.py` and `analysis.py`.
- `eda.py`: exploratory data analysis (summaries, plots and checks of
  the statistical test assumptions).
- `analysis.py`: the statistical tests, effect sizes, robustness
  checks and figures for the three research questions.
- `results/`: the saved test results and figures, so they can be seen
  without rerunning the code.

The `data/` folder is not included in this repository because the
files are large; follow "Getting the data" above to download them.
- `test_project.py`: tests for `process_data.py`, `analysis.py` and
  `eda.py` on small tables with known answers.
