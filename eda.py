"""
Benjamin Stone
CSE 163 AD
EDA for final project.

Run download_data.py first. This prints a short summary of each
dataset and of the joined data, checks the assumptions of the
statistical tests, and saves 2 plots for each joined dataset (6 in
total) in the plots folder.
"""
import os

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

import process_data


def summarize(name: str, df: pd.DataFrame, columns: list[str]) -> None:
    """
    Prints the given name, the number of rows and columns in df, and
    the missing values and a summary of each of the given columns.
    """
    print()
    print('==========', name, '==========')
    print('Rows:', len(df), ' Columns:', len(df.columns))
    print('Missing values:')
    print(df[columns].isna().sum())
    print(df[columns].describe(include='all').round(2))


def save(title: str, filename: str) -> None:
    """
    Adds the given title to the current plot and saves it in the plots
    folder under the given file name.
    """
    plt.title(title)
    plt.savefig('plots/' + filename, bbox_inches='tight')
    plt.close()


def smallest_expected(df: pd.DataFrame, column: str) -> float:
    """
    Takes in a DataFrame with an outcome column and the name of another
    column, and returns the smallest expected count in the chi-square
    table of that column against outcome.
    """
    table = pd.crosstab(df[column], df['outcome'])
    row_totals = table.sum(axis=1)
    column_totals = table.sum(axis=0)
    return row_totals.min() * column_totals.min() / row_totals.sum()


def check_chi_square(df: pd.DataFrame, column: str) -> None:
    """
    Prints the table of the given column against outcome and its
    smallest expected count, which must be at least 5 for a chi-square
    test.
    """
    print()
    print('Chi-square check for', column)
    print(pd.crosstab(df[column], df['outcome']))
    smallest = smallest_expected(df, column)
    print('Smallest expected count:', round(smallest, 2),
          '(needs to be at least 5)')


def check_mann_whitney(df: pd.DataFrame, column: str) -> None:
    """
    Prints the number of drugs and the median of the given column for
    approved and failed drugs, to check the groups for a Mann-Whitney U
    test.
    """
    print()
    print('Mann-Whitney check for', column)
    print(df.groupby('outcome')[column].agg(['count', 'median']).round(2))


def main():
    sns.set()
    pd.set_option('display.width', 200)
    os.makedirs('plots', exist_ok=True)
    drugs = pd.read_csv('data/drugs.csv')
    links = pd.read_csv('data/links.csv')
    trials = pd.read_csv('data/trials.csv')
    potency = pd.read_csv('data/potency.csv')
    sec = pd.read_csv('data/sec.csv')
    orphan = pd.read_csv('data/orphan.csv')

    # Each dataset on its own (summaries only)
    summarize('ChEMBL drugs', drugs,
              ['molecule_type', 'max_phase', 'full_mwt', 'alogp', 'psa'])
    print(drugs['molecule_type'].value_counts())
    summarize('ClinicalTrials.gov trials', trials,
              ['start_year', 'overall_status', 'sponsor_class'])
    print(trials['sponsor_class'].value_counts())
    sec['rd_millions'] = sec['rd_expense'] / 1000000
    summarize('SEC R&D spending', sec, ['year', 'rd_millions'])
    summarize('FDA orphan designations', orphan,
              ['generic_name', 'designation_date', 'status'])

    # Joined: ChEMBL + ClinicalTrials.gov
    joined = process_data.join_drugs_trials(drugs, links, trials)
    joined = process_data.add_outcome(joined)
    best = potency.groupby('molecule_chembl_id')['pchembl_value'].max()
    joined = joined.merge(best.reset_index(), how='left')
    groups = process_data.SPONSOR_GROUPS
    joined['sponsor_class'] = joined['sponsor_class'].map(groups)
    summarize('Joined: ChEMBL + ClinicalTrials.gov', joined,
              ['outcome', 'molecule_type', 'first_year', 'pchembl_value'])
    print(joined.groupby('molecule_type')['approved'].mean().round(2))
    sns.catplot(data=joined, y='molecule_type', x='approved', kind='bar',
                errorbar=None)
    plt.xlabel('Share of drugs approved')
    save('Approval rate by drug type', 'joined_rate_type.png')
    sns.catplot(data=joined, x='outcome', y='pchembl_value', kind='box')
    save('Potency of approved and failed drugs', 'joined_potency.png')

    # Joined: + SEC
    clean = process_data.clean_company
    joined['company'] = joined['lead_sponsor'].apply(clean)
    sec['company'] = sec['entity_name'].apply(clean)
    typical = sec.groupby('company')['rd_millions'].median().reset_index()
    joined = joined.merge(typical, how='left')
    industry = joined[joined['sponsor_class'] == 'Industry']
    summarize('Joined: + SEC (industry sponsors)', industry,
              ['outcome', 'rd_millions'])
    print('Industry drugs matched to SEC:',
          industry['rd_millions'].notna().sum(), 'of', len(industry))
    sns.catplot(data=joined, y='sponsor_class', x='approved', kind='bar',
                errorbar=None)
    plt.xlabel('Share of drugs approved')
    save('Approval rate by sponsor type', 'joined_rate_sponsor.png')
    sns.catplot(data=industry, x='outcome', y='rd_millions', kind='box')
    plt.yscale('log')
    save('Sponsor R&D of approved and failed drugs', 'joined_rd.png')

    # Joined: + FDA orphan list
    orphan_names = orphan['generic_name'].str.upper()
    joined['orphan'] = joined['pref_name'].str.upper().isin(orphan_names)
    summarize('Joined: + FDA orphan list', joined, ['orphan'])
    print(joined.groupby('orphan')['approved'].mean().round(2))
    sns.catplot(data=joined, x='orphan', y='approved', kind='bar',
                errorbar=None)
    plt.ylabel('Share of drugs approved')
    save('Approval rate of orphan drugs', 'joined_rate_orphan.png')
    sns.catplot(data=joined, y='molecule_type', hue='orphan', kind='count')
    save('Orphan drugs by drug type', 'joined_orphan_type.png')

    # Statistical test assumption checks
    print()
    print('========== Test assumption checks ==========')
    for column in ['molecule_type', 'sponsor_class', 'orphan']:
        check_chi_square(joined, column)
    for column in ['pchembl_value', 'alogp', 'rd_millions']:
        check_mann_whitney(joined, column)


if __name__ == '__main__':
    main()
