What Predicts FDA Approval from Clinical Trials?

Benjamin Stone, CSE 163 AD

This project compares approved drugs with drugs whose development
stopped, using data from ChEMBL, ClinicalTrials.gov, SEC EDGAR and the
FDA orphan drug list.

Setup

Install these libraries:

pip install pandas requests matplotlib seaborn scipy openpyxl

Getting the data

1. Go to https://www.accessdata.fda.gov/scripts/opdlisting/oopd/index.cfm
   Leave every field blank, choose All designations and Download Excel
   file, and run the search. If the file is .xls, open it in Excel and
   save it as an Excel Workbook (.xlsx). Save it as
   data/orphan_designations.xlsx in this folder.
2. In download_data.py, put your name and email in HEADERS.
3. Run python download_data.py. This downloads the rest of the data
   into the data folder. It takes several hours. If it stops, run it
   again and it continues where it left off.

The data folder is not included here because the files are large.

Running the code

Run these in order from this folder:

1. python download_data.py (downloads the data, only needed once)
2. python eda.py (exploratory data analysis)
3. python analysis.py (statistical tests and figures, saved in results)
4. python test_project.py (runs the tests)

Files

download_data.py: downloads the data and saves it as CSV files

process_data.py: joins the datasets into one table, one row per drug

eda.py: exploratory data analysis

analysis.py: statistical tests and figures for the three research questions

test_project.py: tests for the other files
