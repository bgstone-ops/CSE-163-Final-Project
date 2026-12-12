"""
Benjamin Stone
CSE 163 AD
Loads the CSV files saved by download_data.py and joins them into one
table with one row per drug, used by eda.py and analysis.py.
"""
import pandas as pd

DATA_FOLDER = 'data/'
COMPANY_WORDS = ['INC', 'CORP', 'CORPORATION', 'CO', 'COMPANY', 'LTD',
                 'LLC', 'PLC', 'AG', 'SA', 'THE']
SPONSOR_GROUPS = {'INDUSTRY': 'Industry', 'OTHER': 'Academic/hospital',
                  'NETWORK': 'Academic/hospital', 'NIH': 'Government',
                  'FED': 'Government', 'OTHER_GOV': 'Government'}
STOPPED = ['TERMINATED', 'WITHDRAWN', 'SUSPENDED']
RUNNING = ['RECRUITING', 'NOT_YET_RECRUITING', 'ACTIVE_NOT_RECRUITING',
           'ENROLLING_BY_INVITATION']
DATASETS = ['drugs', 'links', 'trials', 'potency', 'targets', 'sec',
            'orphan']
# Drug types and target classes with fewer drugs than these are grouped
# into Other, so every chi-square table has large enough counts
MIN_TYPE_DRUGS = 20
MIN_CLASS_DRUGS = 15


def load_data(folder: str = DATA_FOLDER) -> dict[str, pd.DataFrame]:
    """
    Takes in the folder holding the downloaded CSV files and returns a
    dictionary from each dataset's name (such as 'drugs') to its
    DataFrame.
    """
    data = {}
    for name in DATASETS:
        data[name] = pd.read_csv(folder + name + '.csv')
    return data


def clean_company(name: str | None) -> str | None:
    """
    Takes in a company name and returns it in capitals without periods,
    commas or words like INC, so 'Pfizer Inc.' and 'PFIZER INC' both
    become 'PFIZER'. Returns None if name is missing.
    """
    if not isinstance(name, str):
        return None
    words = name.upper().replace('.', '').replace(',', '').split()
    kept = []
    for word in words:
        if word not in COMPANY_WORDS:
            kept.append(word)
    return ' '.join(kept)


def join_drugs_trials(drugs: pd.DataFrame, links: pd.DataFrame,
                      trials: pd.DataFrame) -> pd.DataFrame:
    """
    Takes in the drugs, drug-trial links and trials DataFrames and
    returns one row per drug with a dated trial: the drug's columns
    plus the start year (first_year) and sponsor of its first trial and
    the start year (last_year) and status (last_status) of its last
    trial.
    """
    df = links.merge(trials, left_on='nct_id', right_on='nct_id')
    df = df.dropna(subset=['start_year']).sort_values('start_year')
    first = df.drop_duplicates(subset='molecule_chembl_id', keep='first')
    last = df.drop_duplicates(subset='molecule_chembl_id', keep='last')
    first = first[['molecule_chembl_id', 'start_year', 'lead_sponsor',
                   'sponsor_class']].rename(columns={'start_year':
                                                     'first_year'})
    last = last[['molecule_chembl_id', 'start_year', 'overall_status']]
    last = last.rename(columns={'start_year': 'last_year',
                                'overall_status': 'last_status'})
    joined = drugs.merge(first, on='molecule_chembl_id')
    return joined.merge(last, on='molecule_chembl_id')


def add_outcome(df: pd.DataFrame, current_year: int = 2026) -> pd.DataFrame:
    """
    Takes in a DataFrame from join_drugs_trials and returns a new
    DataFrame of the drugs whose first trial started from 2000 through
    2022, with an outcome column: 'approved' if max_phase is 4, and
    'failed' if the last trial was stopped, or started 3 or more years
    before current_year and is not still running. Drugs still in
    development are left out. Also adds an approved column that is True
    for approved drugs.
    """
    in_window = (df['first_year'] >= 2000) & (df['first_year'] <= 2022)
    df = df[in_window].copy()
    stopped = df['last_status'].isin(STOPPED)
    running = df['last_status'].isin(RUNNING)
    old = df['last_year'] <= current_year - 3
    df['outcome'] = 'in development'
    df.loc[stopped | (old & ~running), 'outcome'] = 'failed'
    df.loc[df['max_phase'] == 4, 'outcome'] = 'approved'
    df = df[df['outcome'] != 'in development'].copy()
    df['approved'] = df['outcome'] == 'approved'
    return df


def group_small(series: pd.Series, min_count: int,
                label: str = 'Other') -> pd.Series:
    """
    Takes in a Series of categories and returns a new Series in which
    every category that appears fewer than min_count times is replaced
    by label. Missing values stay missing.
    """
    counts = series.map(series.value_counts())
    return series.where((counts >= min_count) | series.isna(), label)


def build_joined(data: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """
    Takes in the dictionary from load_data and returns one row per drug
    with a known outcome, with these columns added: drug_type (small
    drug types grouped into Other), target_class, pchembl_value (best
    potency against the drug's own targets), sponsor_class (Industry,
    Academic/hospital or Government), industry ('Industry' or
    'Non-industry'), rd_millions (the industry sponsor's median yearly
    R&D in $ millions, if it reports to the SEC) and orphan (True if
    the drug is on the FDA orphan list).
    """
    joined = add_outcome(join_drugs_trials(data['drugs'], data['links'],
                                           data['trials']))
    joined['drug_type'] = group_small(joined['molecule_type'], MIN_TYPE_DRUGS)

    targets = data['targets'].drop_duplicates(subset='molecule_chembl_id')
    targets = targets[['molecule_chembl_id', 'class_l1']]
    joined = joined.merge(targets, on='molecule_chembl_id', how='left')
    joined['target_class'] = group_small(joined['class_l1'], MIN_CLASS_DRUGS)

    potency = data['potency'].groupby('molecule_chembl_id')['pchembl_value']
    joined = joined.merge(potency.max().reset_index(), how='left')

    joined['sponsor_class'] = joined['sponsor_class'].map(SPONSOR_GROUPS)
    joined['industry'] = 'Non-industry'
    joined.loc[joined['sponsor_class'] == 'Industry', 'industry'] = \
        'Industry'

    sec = data['sec'].copy()
    sec['rd_millions'] = sec['rd_expense'] / 1000000
    sec['company'] = sec['entity_name'].apply(clean_company)
    typical = sec.groupby('company')['rd_millions'].median().reset_index()
    joined['company'] = joined['lead_sponsor'].apply(clean_company)
    joined = joined.merge(typical, on='company', how='left')
    joined.loc[joined['industry'] != 'Industry', 'rd_millions'] = None

    orphan_names = data['orphan']['generic_name'].str.upper()
    joined['orphan'] = joined['pref_name'].str.upper().isin(orphan_names)
    return joined
