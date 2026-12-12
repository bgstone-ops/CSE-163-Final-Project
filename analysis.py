"""
Benjamin Stone
CSE 163 AD
Answers the three research questions. Run download_data.py first.
This runs a statistical test for each comparison, applies a
Bonferroni correction, prints the results with their effect sizes and
saves them to results/test_results.csv. It also saves the standardized
residuals for question 1 to results/q1_residuals_drug_type.csv and
results/q1_residuals_target_class.csv, and one figure per research
question in the results folder.
"""
import os

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from scipy import stats

import process_data

RESULTS_FOLDER = 'results/'
ALPHA = 0.05


def approval_rates(df: pd.DataFrame, column: str) -> pd.DataFrame:
    """
    Takes in a DataFrame with an approved column and the name of a
    category column. Returns one row per category with the number of
    drugs, the number approved and the approval rate, sorted from the
    highest rate to the lowest.
    """
    groups = df.groupby(column)['approved']
    rates = pd.DataFrame({'drugs': groups.count(),
                          'approved': groups.sum(),
                          'rate': groups.mean()})
    return rates.sort_values('rate', ascending=False).reset_index()


def chi_square_test(df: pd.DataFrame, column: str) -> dict:
    """
    Takes in a DataFrame with an approved column and the name of a
    category column, and tests whether approval depends on that column.
    Uses a chi-square test of independence, or Fisher's exact test for
    a table with 2 rows when an expected count is below 5. Returns a
    dictionary with the test's name, statistic, p-value, the smallest
    expected count and Cramer's V, the strength of the link from 0
    (none) to 1 (approval fully decided by the column).
    """
    table = pd.crosstab(df[column], df['approved'])
    statistic, p_value, _, expected = stats.chi2_contingency(table)
    smallest = expected.min()
    n = table.values.sum()
    cramers_v = (statistic / (n * (min(table.shape) - 1))) ** 0.5
    test = 'Chi-square'
    if smallest < 5 and len(table) == 2:
        statistic, p_value = stats.fisher_exact(table)
        test = "Fisher's exact"
    return {'test': test, 'statistic': statistic, 'p_value': p_value,
            'min_expected': smallest, 'cramers_v': cramers_v}


def standardized_residuals(df: pd.DataFrame, column: str) -> pd.DataFrame:
    """
    Takes in a DataFrame with an approved column and the name of a
    category column. Returns one row per category with the number of
    drugs, the number approved, the number expected to be approved if
    approval did not depend on the column, and the adjusted
    standardized residual of the approved count. A residual above 2 or
    below -2 means that category was approved clearly more or less
    often than expected. Rows are sorted from the highest residual to
    the lowest.
    """
    table = pd.crosstab(df[column], df['approved'])
    n = table.values.sum()
    drugs = table.sum(axis=1)
    rate = table[True].sum() / n
    expected = drugs * rate
    spread = (expected * (1 - drugs / n) * (1 - rate)) ** 0.5
    result = pd.DataFrame({'drugs': drugs, 'approved': table[True],
                           'expected': expected,
                           'residual': (table[True] - expected) / spread})
    return result.sort_values('residual', ascending=False).reset_index()


def mann_whitney_test(df: pd.DataFrame, column: str) -> dict:
    """
    Takes in a DataFrame with an approved column and the name of a
    numeric column, and tests whether approved and failed drugs differ
    in that column with a two-sided Mann-Whitney U test, ignoring
    missing values. Returns a dictionary with the test's name,
    statistic, p-value, the number of drugs and median in each group,
    and the rank-biserial correlation, the strength of the difference
    from -1 (every approved value is smaller than every failed value)
    to 1 (every approved value is larger), with 0 meaning no difference.
    """
    approved = df.loc[df['approved'], column].dropna()
    failed = df.loc[~df['approved'], column].dropna()
    result = stats.mannwhitneyu(approved, failed, alternative='two-sided')
    rank_biserial = 2 * result.statistic / (len(approved) * len(failed)) - 1
    return {'test': 'Mann-Whitney U', 'statistic': result.statistic,
            'p_value': result.pvalue, 'n_approved': len(approved),
            'n_failed': len(failed), 'median_approved': approved.median(),
            'median_failed': failed.median(),
            'rank_biserial': rank_biserial}


def run_tests(joined: pd.DataFrame) -> pd.DataFrame:
    """
    Takes in the joined data from process_data.build_joined, runs every
    test for the three research questions and returns one row per test
    with its question, variable, p-value and whether it is significant
    after a Bonferroni correction.
    """
    small = joined[joined['molecule_type'] == 'Small molecule']
    tests = [(1, 'drug_type', chi_square_test(joined, 'drug_type')),
             (1, 'target_class', chi_square_test(joined, 'target_class'))]
    for column in ['pchembl_value', 'alogp', 'full_mwt', 'psa']:
        tests.append((2, column, mann_whitney_test(small, column)))
    tests.append((3, 'industry', chi_square_test(joined, 'industry')))
    tests.append((3, 'rd_millions', mann_whitney_test(joined,
                                                      'rd_millions')))
    tests.append((3, 'orphan', chi_square_test(joined, 'orphan')))
    rows = []
    for question, variable, result in tests:
        rows.append(dict(result, question=question, variable=variable))
    results = pd.DataFrame(rows)
    results['bonferroni_alpha'] = ALPHA / len(results)
    results['significant'] = results['p_value'] < results['bonferroni_alpha']
    return results


def robustness_checks(joined: pd.DataFrame) -> pd.DataFrame:
    """
    Takes in the joined data and repeats the sponsor and orphan tests
    for small molecules only, to check that these results are not
    explained by differences in drug type. Also repeats the drug type
    test without drugs of unknown type, to check that this group alone
    does not explain the result. Returns one row per test.
    """
    small = joined[joined['molecule_type'] == 'Small molecule']
    rows = []
    for column in ['industry', 'orphan']:
        rows.append(dict(chi_square_test(small, column), variable=column,
                         subset='Small molecules only'))
    known = joined[joined['drug_type'] != 'Unknown']
    rows.append(dict(chi_square_test(known, 'drug_type'),
                     variable='drug_type', subset='Known drug type only'))
    return pd.DataFrame(rows)


def count_labels(df: pd.DataFrame, column: str,
                 separator: str = ' ') -> tuple[pd.DataFrame, list[str]]:
    """
    Takes in a DataFrame with an approved column, the name of a category
    column and the text to put between a category and its count.
    Returns a copy of the DataFrame with a label column giving each
    drug's category and the number of drugs in it, such as
    'Protein (n=23)', and with approved as 1 or 0, along with the list
    of labels sorted from the highest approval rate to the lowest.
    """
    rates = approval_rates(df, column)
    labels = rates[column].astype(str) + separator + '(n=' + \
        rates['drugs'].astype(str) + ')'
    df = df.copy()
    df['label'] = df[column].map(dict(zip(rates[column], labels)))
    df['approved'] = df['approved'].astype(int)
    return df, list(labels)


def rate_bar(df: pd.DataFrame, column: str, ax: plt.Axes,
             title: str) -> None:
    """
    Draws the approval rate for each value of column on the given axes
    as a dot with a 95% bootstrap confidence interval, with the number
    of drugs in each label.
    """
    df, labels = count_labels(df, column)
    sns.pointplot(data=df, x='approved', y='label', order=labels, ax=ax,
                  color='steelblue', errorbar=('ci', 95), seed=163,
                  linestyle='none', capsize=0.1)
    ax.set_xlabel('Share of drugs approved')
    ax.set_ylabel('')
    ax.set_xlim(0, 0.8)
    ax.set_title(title)


def rate_column(df: pd.DataFrame, column: str, ax: plt.Axes,
                title: str) -> None:
    """
    Draws a vertical bar chart of the approval rate for each value of
    column on the given axes, with a 95% bootstrap confidence interval
    on each bar and the number of drugs under each label.
    """
    df, labels = count_labels(df, column, '\n')
    sns.barplot(data=df, x='label', y='approved', order=labels, ax=ax,
                color='steelblue', errorbar=('ci', 95), seed=163,
                capsize=0.2)
    ax.set_xlabel('')
    ax.set_ylabel('Share of drugs approved')
    ax.set_ylim(0, 0.7)
    ax.set_title(title)


def median_bar(df: pd.DataFrame, column: str, ax: plt.Axes,
               title: str) -> None:
    """
    Draws a bar chart of the median of column for approved and failed
    drugs on the given axes, with a 95% bootstrap confidence interval
    for each median as an error bar.
    """
    sns.barplot(data=df, x='outcome', y=column, ax=ax,
                order=['approved', 'failed'], estimator='median',
                errorbar=('ci', 95), seed=163, color='steelblue',
                capsize=0.2)
    ax.set_title(title)
    ax.set_xlabel('')
    ax.set_ylabel('Median')


def plot_question_1(joined: pd.DataFrame) -> None:
    """Saves the figure for research question 1 in the results folder."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
    rate_bar(joined, 'drug_type', ax1, '(a) Approval rate by drug type')
    rate_bar(joined.dropna(subset=['target_class']), 'target_class', ax2,
             '(b) Approval rate by target class')
    fig.tight_layout()
    fig.savefig(RESULTS_FOLDER + 'q1_drug_properties.png', dpi=150)
    plt.close(fig)


def types_with_data(df: pd.DataFrame, column: str,
                    min_count: int = 5) -> pd.DataFrame:
    """
    Takes in a DataFrame and the name of a numeric column, and returns
    the rows of the drug types that have at least min_count approved
    and min_count failed drugs with a value in that column.
    """
    counts = df.dropna(subset=[column]).groupby(['drug_type', 'outcome'])
    counts = counts.size().unstack(fill_value=0)
    keep = counts[(counts.min(axis=1) >= min_count)].index
    return df[df['drug_type'].isin(keep)].dropna(subset=[column])


def plot_question_2(joined: pd.DataFrame) -> None:
    """
    Saves the figure for research question 2 in the results folder: one
    bar chart per property, with a pair of bars (approved and failed)
    for each drug type that has enough data, showing the mean with a
    95% confidence interval.
    """
    columns = [('pchembl_value', '(a) Potency (pChEMBL)'),
               ('alogp', '(b) Lipophilicity (ALogP)'),
               ('full_mwt', '(c) Molecular weight (Da)'),
               ('psa', '(d) Polar surface area')]
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.5))
    for ax, (column, title) in zip(axes, columns):
        sns.barplot(data=types_with_data(joined, column), x='drug_type',
                    y=column, hue='outcome',
                    hue_order=['approved', 'failed'], ax=ax,
                    errorbar=('ci', 95), seed=163, capsize=0.15)
        ax.set_title(title)
        ax.set_xlabel('')
        ax.set_ylabel('Mean')
        ax.legend(title='')
    fig.tight_layout()
    fig.savefig(RESULTS_FOLDER + 'q2_preclinical.png', dpi=150)
    plt.close(fig)


def plot_question_3(joined: pd.DataFrame) -> None:
    """Saves the figure for research question 3 in the results folder."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    rate_column(joined, 'sponsor_class', axes[0],
                '(a) Approval rate by sponsor type')
    median_bar(joined.dropna(subset=['rd_millions']), 'rd_millions',
               axes[1], '(b) Sponsor yearly R&D (industry, SEC match)')
    axes[1].set_ylabel('Median, $ millions')
    labeled = joined.copy()
    labeled['orphan'] = labeled['orphan'].map({True: 'Orphan drug',
                                               False: 'Not orphan'})
    rate_column(labeled, 'orphan', axes[2],
                '(c) Approval rate by orphan status')
    fig.tight_layout()
    fig.savefig(RESULTS_FOLDER + 'q3_developer_economic.png', dpi=150)
    plt.close(fig)


def main():
    sns.set()
    pd.set_option('display.width', 200)
    os.makedirs(RESULTS_FOLDER, exist_ok=True)
    joined = process_data.build_joined(process_data.load_data())
    print('Drugs with a known outcome:', len(joined), '(approved:',
          joined['approved'].sum(), ')')
    for column in ['drug_type', 'target_class', 'sponsor_class',
                   'industry', 'orphan']:
        print()
        print(approval_rates(joined, column).round(3))

    results = run_tests(joined)
    print()
    print(results.round(5))
    results.to_csv(RESULTS_FOLDER + 'test_results.csv', index=False)
    print()
    print(robustness_checks(joined).round(5))
    for column in ['drug_type', 'target_class']:
        residuals = standardized_residuals(joined, column)
        print()
        print(residuals.round(2))
        residuals.to_csv(RESULTS_FOLDER + 'q1_residuals_' + column + '.csv',
                         index=False)
    print()
    print('Industry drugs matched to SEC:',
          joined['rd_millions'].notna().sum(), 'of',
          (joined['industry'] == 'Industry').sum())

    plot_question_1(joined)
    plot_question_2(joined)
    plot_question_3(joined)


if __name__ == '__main__':
    main()
