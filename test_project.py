"""
Benjamin Stone
CSE 163 AD
Tests the functions in process_data.py, analysis.py and eda.py on
small tables where the correct answers are known.
"""
import pandas as pd

import analysis
import eda
import process_data


def make_test_data() -> dict[str, pd.DataFrame]:
    """
    Returns a small version of every dataset. Drug A (a protein from
    Pfizer, on the orphan list) has two trials and is approved. Drug B
    (an industry small molecule) failed: its trial was terminated.
    Drug C is still recruiting. Drug D (an academic small molecule)
    failed: its last trial ended in 2010.
    """
    drugs = pd.DataFrame({
        'molecule_chembl_id': ['A', 'B', 'C', 'D'],
        'pref_name': ['ALPHAMAB', 'BETANIB', 'GAMMANIB', 'DELTANIB'],
        'molecule_type': ['Protein', 'Small molecule', 'Small molecule',
                          'Small molecule'],
        'max_phase': [4, 2, 2, 1]
    })
    links = pd.DataFrame({'molecule_chembl_id': ['A', 'A', 'B', 'C', 'D'],
                          'nct_id': ['N1', 'N2', 'N3', 'N4', 'N5']})
    trials = pd.DataFrame({
        'nct_id': ['N1', 'N2', 'N3', 'N4', 'N5'],
        'start_year': [2010, 2005, 2012, 2015, 2010],
        'overall_status': ['COMPLETED', 'COMPLETED', 'TERMINATED',
                           'RECRUITING', 'COMPLETED'],
        'lead_sponsor': ['Pfizer Inc.', 'Pfizer', 'Acme Bio', 'UW', 'UW'],
        'sponsor_class': ['INDUSTRY', 'INDUSTRY', 'INDUSTRY', 'OTHER',
                          'OTHER']
    })
    potency = pd.DataFrame({'molecule_chembl_id': ['A', 'A', 'B'],
                            'pchembl_value': [7.0, 9.0, 6.0]})
    targets = pd.DataFrame({'molecule_chembl_id': ['A', 'B'],
                            'class_l1': ['Enzyme', 'Enzyme']})
    sec = pd.DataFrame({'entity_name': ['PFIZER INC', 'PFIZER INC'],
                        'year': [2005, 2006],
                        'rd_expense': [1000000000, 3000000000]})
    orphan = pd.DataFrame({'generic_name': ['alphamab']})
    return {'drugs': drugs, 'links': links, 'trials': trials,
            'potency': potency, 'targets': targets, 'sec': sec,
            'orphan': orphan}


def test_clean_company() -> None:
    """Tests the function clean_company."""
    assert process_data.clean_company('Pfizer Inc.') == 'PFIZER'
    assert process_data.clean_company('PFIZER INC') == 'PFIZER'
    assert process_data.clean_company('Merck & Co., Inc.') == 'MERCK &'
    assert process_data.clean_company(None) is None


def test_join_drugs_trials() -> None:
    """Tests the function join_drugs_trials."""
    data = make_test_data()
    joined = process_data.join_drugs_trials(data['drugs'], data['links'],
                                            data['trials'])
    joined = joined.set_index('molecule_chembl_id')
    assert len(joined) == 4
    assert joined.loc['A', 'first_year'] == 2005
    assert joined.loc['A', 'last_year'] == 2010
    assert joined.loc['A', 'lead_sponsor'] == 'Pfizer'
    assert joined.loc['B', 'last_status'] == 'TERMINATED'


def test_add_outcome() -> None:
    """Tests the function add_outcome."""
    data = make_test_data()
    joined = process_data.join_drugs_trials(data['drugs'], data['links'],
                                            data['trials'])
    result = process_data.add_outcome(joined).set_index('molecule_chembl_id')
    # Drug C is still recruiting, so it is left out
    assert sorted(result.index) == ['A', 'B', 'D']
    assert result.loc['A', 'outcome'] == 'approved'
    assert result.loc['B', 'outcome'] == 'failed'
    assert result.loc['D', 'outcome'] == 'failed'
    assert result.loc['A', 'approved']
    assert not result.loc['B', 'approved']


def test_group_small() -> None:
    """Tests the function group_small."""
    series = pd.Series(['x', 'x', 'x', 'y', None])
    result = process_data.group_small(series, 2)
    assert list(result[:4]) == ['x', 'x', 'x', 'Other']
    assert pd.isna(result[4])


def test_build_joined() -> None:
    """Tests the function build_joined."""
    joined = process_data.build_joined(make_test_data())
    joined = joined.set_index('molecule_chembl_id')
    assert sorted(joined.index) == ['A', 'B', 'D']
    # Best potency of A's two results; D has no potency result
    assert joined.loc['A', 'pchembl_value'] == 9.0
    assert pd.isna(joined.loc['D', 'pchembl_value'])
    # Pfizer's median yearly R&D is $2,000 million
    assert joined.loc['A', 'rd_millions'] == 2000
    assert pd.isna(joined.loc['B', 'rd_millions'])
    assert joined.loc['D', 'industry'] == 'Non-industry'
    assert joined.loc['D', 'sponsor_class'] == 'Academic/hospital'
    assert joined.loc['A', 'orphan']
    assert not joined.loc['B', 'orphan']


def test_approval_rates() -> None:
    """Tests the function approval_rates."""
    df = pd.DataFrame({'group': ['x', 'x', 'x', 'y'],
                       'approved': [True, False, False, True]})
    rates = analysis.approval_rates(df, 'group').set_index('group')
    assert rates.loc['x', 'drugs'] == 3
    assert rates.loc['x', 'rate'] == 1 / 3
    assert rates.loc['y', 'rate'] == 1


def test_count_labels() -> None:
    """
    Tests the function count_labels. Group y (1 of 1 approved) comes
    before group x (1 of 3 approved), and the input is not changed.
    """
    df = pd.DataFrame({'group': ['x', 'x', 'x', 'y'],
                       'approved': [True, False, False, True]})
    labeled, labels = analysis.count_labels(df, 'group')
    assert labels == ['y (n=1)', 'x (n=3)']
    assert list(labeled['label']) == ['x (n=3)'] * 3 + ['y (n=1)']
    assert list(labeled['approved']) == [1, 0, 0, 1]
    assert 'label' not in df.columns
    assert analysis.count_labels(df, 'group', '\n')[1][0] == 'y\n(n=1)'


def test_types_with_data() -> None:
    """
    Tests the function types_with_data. Type x has 5 approved and 5
    failed drugs with a value, so it is kept; type y has only 1 failed
    drug, so it is dropped, and so is x's missing value.
    """
    df = pd.DataFrame({
        'drug_type': ['x'] * 11 + ['y'] * 6,
        'outcome': (['approved'] * 5 + ['failed'] * 6 +
                    ['approved'] * 5 + ['failed']),
        'value': [1.0] * 10 + [None] + [1.0] * 6
    })
    result = analysis.types_with_data(df, 'value')
    assert list(result['drug_type'].unique()) == ['x']
    assert len(result) == 10


def test_chi_square_test() -> None:
    """
    Tests the function chi_square_test. With 25 approved and 25 failed
    drugs in each group there is no difference, so the statistic is 0
    and the p-value is 1. With 4 drugs in all, an expected count is
    below 5, so Fisher's exact test is used.
    """
    df = pd.DataFrame({'group': ['x'] * 50 + ['y'] * 50,
                       'approved': [True, False] * 50})
    result = analysis.chi_square_test(df, 'group')
    assert result['test'] == 'Chi-square'
    assert result['statistic'] == 0
    assert result['p_value'] == 1
    assert result['min_expected'] == 25
    small = pd.DataFrame({'group': ['x', 'x', 'y', 'y'],
                          'approved': [True, False, True, False]})
    assert analysis.chi_square_test(small, 'group')['test'] == \
        "Fisher's exact"


def test_cramers_v() -> None:
    """
    Tests the Cramer's V that chi_square_test returns. When every group
    has the same approval rate, V is 0. When group x is all approved
    and groups y and z are all failed, approval is fully decided by the
    group, so V is 1.
    """
    same = pd.DataFrame({'group': ['x'] * 50 + ['y'] * 50,
                         'approved': [True, False] * 50})
    assert analysis.chi_square_test(same, 'group')['cramers_v'] == 0
    split = pd.DataFrame({'group': ['x'] * 10 + ['y'] * 10 + ['z'] * 10,
                          'approved': [True] * 10 + [False] * 20})
    result = analysis.chi_square_test(split, 'group')
    assert round(result['cramers_v'], 6) == 1


def test_standardized_residuals() -> None:
    """
    Tests the function standardized_residuals. Groups x and y have 10
    drugs each and half of all drugs are approved, so 5 approvals are
    expected in each. x has 8, so its residual is
    3 / (5 * 0.5 * 0.5) ** 0.5, and y's is the negative.
    """
    df = pd.DataFrame({'group': ['x'] * 10 + ['y'] * 10,
                       'approved': [True] * 8 + [False] * 2 +
                                   [True] * 2 + [False] * 8})
    result = analysis.standardized_residuals(df, 'group').set_index('group')
    assert result.loc['x', 'expected'] == 5
    assert result.loc['x', 'residual'] == 3 / (5 * 0.5 * 0.5) ** 0.5
    assert result.loc['y', 'residual'] == -3 / (5 * 0.5 * 0.5) ** 0.5
    assert list(result.index) == ['x', 'y']


def test_mann_whitney_test() -> None:
    """
    Tests the function mann_whitney_test. Every approved value is
    larger than every failed value, so the U statistic for the approved
    group is 3 * 3 = 9, and the rank-biserial correlation is 1. The
    missing value is ignored.
    """
    df = pd.DataFrame({'value': [4, 5, 6, 1, 2, 3, None],
                       'approved': [True] * 3 + [False] * 4})
    result = analysis.mann_whitney_test(df, 'value')
    assert result['statistic'] == 9
    assert result['n_approved'] == 3
    assert result['n_failed'] == 3
    assert result['median_approved'] == 5
    assert result['median_failed'] == 2
    assert result['rank_biserial'] == 1


def test_smallest_expected() -> None:
    """
    Tests the function smallest_expected in eda.py. Row totals are 10
    and 30 and column totals are 20 and 20, so the smallest expected
    count is 10 * 20 / 40 = 5.
    """
    df = pd.DataFrame({
        'group': ['x'] * 10 + ['y'] * 30,
        'outcome': ['approved'] * 5 + ['failed'] * 5 +
                   ['approved'] * 15 + ['failed'] * 15
    })
    assert eda.smallest_expected(df, 'group') == 5


def main():
    test_clean_company()
    test_join_drugs_trials()
    test_add_outcome()
    test_group_small()
    test_build_joined()
    test_approval_rates()
    test_count_labels()
    test_types_with_data()
    test_chi_square_test()
    test_cramers_v()
    test_standardized_residuals()
    test_mann_whitney_test()
    test_smallest_expected()
    print('All tests passed!')


if __name__ == '__main__':
    main()
