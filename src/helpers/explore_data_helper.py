
import pandas as pd
import os
import numpy as np
from pathlib import Path

from utils.paths import   ANALYSIS_DIR

def list_case_indices(root_path=None):
    if not root_path:
        root_path = ANALYSIS_DIR

    locations = ["Cancun", "Huixquilucan"]
    with_fvds_options = [True, False]
    soil_types = ["Hard rock", "Soft soil"]
    wind_bases = ["44", "22"]
    wind_vibrations_options = ["Across", "Along"]

    cases = []
    idx = 0

    for loc in locations:
        for with_fvds in with_fvds_options:
            for soil_type in soil_types:
                for wind_base in wind_bases:
                    for wind_vibration in wind_vibrations_options:
                        idx += 1

                        place = (
                            f"{loc} (hurricane cat 3)"
                            if loc == "Cancun"
                            else f"{loc} (extra tropical wind)"
                        )

                        fvds = "With FVDs" if with_fvds else "Without FVDs"

                        folder_path = (
                            Path(root_path)
                            / place
                            / fvds
                            / soil_type
                            / f"Wind (B = {wind_base} m)"
                            / f"{wind_vibration}-wind vibrations"
                        )

                        cases.append((idx, str(folder_path)))
                        #print(f"{idx:2d} -> {folder_path}")

    return cases


def get_data(RESULTS_CASE_PATH,
             which_results = "wind_concomitant",
             add_rms = True):

    if which_results not in ['max', 'wind_concomitant', 'vel_concomitant', 'acc_concomitant',
                             'drift_concomitant', 'disp_concomitant',
                             'all_merged_concomitant']:
        raise ValueError("Invalid which_results option. Choose from 'max', 'wind_concomitant', 'vel_concomitant', 'acc_concomitant', 'drift_concomitant', 'disp_concomitant', 'all_merged_concomitant'.")

    DATA_CASE_PATH = RESULTS_CASE_PATH / f"{'max_results_all' if which_results == 'max' else 'max_concomitant_results_all'}"

    if which_results == 'max':

        merge_databases = False
        add_rms = False
        data = pd.read_csv(DATA_CASE_PATH / "max_results_all.csv")
        names_dict = {'V_max': 'v',
                      'V_rms': 'v_rms',
                      'D_max': 'u',
                      'D_rms': 'u_rms',
                      'A_max': 'a',
                      'A_rms': 'a_rms',
                      'Drift_max': 'd',
                      'Drift_rms': 'd_rms',
                      'F_max': 'w',
                      'F_rms': 'w_rms'}
        # rename the columns according names_dict
        data = data.rename(columns=names_dict)
        col_order = ['simulation', 'mp', 'w', 'v', 'a', 'd', 'u',
                     'v_rms', 'd_rms', 'a_rms', 'd_rms']
        data = data[col_order]
        data = data.rename(columns={'mp':'h'})

    elif which_results == 'all_merged_concomitant':
        names_dict = {'Velocidades': 'v',
                      'Desplazamientos': 'u',
                      'Aceleraciones': 'a',
                      'Drift': 'd',
                      'Viento': 'w'}
        dic_names = {
            'V_max': 'v',
            'F_max': 'w',
            'Drift_max': 'd',
            'A_max': 'a',
            'D_max': 'u',
            'measure_point': 'h', }
        col_order = ['simulation', 'h', 'w', 'v', 'a', 'd', 'u']

        files = os.listdir(DATA_CASE_PATH)
        add_rms = False
        data = [pd.read_csv(DATA_CASE_PATH / f) for f in files]

        # rename the columns according names_dict
        for i in range(len(data)):
            data[i] = data[i].rename(columns=names_dict)

        for i in range(len(data)):
            data[i] = data[i].rename(columns=dic_names)

        data = pd.concat(data).reset_index(drop=True)

        data = data[col_order]

    else:
        names_dict = {'Velocidades': 'v',
                      'Desplazamientos': 'u',
                      'Aceleraciones': 'a',
                      'Drift': 'd',
                      'Viento': 'w'}
        dic_names = {
            'V_max': 'v',
            'F_max': 'w',
            'Drift_max': 'd',
            'A_max': 'a',
            'D_max': 'u',
            'measure_point': 'h', }
        col_order = ['simulation', 'h', 'w', 'v', 'a', 'd', 'u']

        files = os.listdir(DATA_CASE_PATH)

        if which_results == 'wind_concomitant':
            file = [f for f in files if f.startswith('fmax_con')][0]
        elif which_results == 'vel_concomitant':
            file = [f for f in files if f.startswith('vmax_con')][0]
        elif which_results == 'acc_concomitant':
            file = [f for f in files if f.startswith('amax_con')][0]
        elif which_results == 'drift_concomitant':
            file = [f for f in files if f.startswith('drmax_con')][0]
        elif which_results == 'disp_concomitant':
            file = [f for f in files if f.startswith('dmax_con')][0]

        data = pd.read_csv(DATA_CASE_PATH / file)
        # rename the columns according names_dict
        data = data.rename(columns=names_dict)
        data = data.rename(columns=dic_names)
        data = data[col_order]

        if add_rms:
            merge_databases = False
            data_max = pd.read_csv(RESULTS_CASE_PATH / 'max_results_all' / "max_results_all.csv")
            rms_colums = ['V_rms', 'D_rms', 'A_rms', 'Drift_rms', 'F_rms']
            rms_colmns_rename = ['v_rms', 'u_rms', 'a_rms', 'd_rms', 'w_rms']
            data_max = data_max.rename(columns={old: new for old, new in zip(rms_colums, rms_colmns_rename)})
            data_rms = data_max[['simulation', 'mp'] + rms_colmns_rename]
            data_rms = data_rms.rename(columns={'mp':'h'})
            data_rms = data_rms[['simulation', 'h', 'w_rms','v_rms','a_rms','d_rms','u_rms']]
            del data_max
            data = data.merge(data_rms, on=['simulation', 'h'], how='left', validate='many_to_one')




    return data


def get_all_correlations(data, corr_type='spearman'):
    variable_names = ['w', 'v', 'u', 'a', 'd']
    # per floor (measure point)
    measure_points, dfm = zip(*list(data.groupby('h')))
    # compute correlation per variable
    # Build a wide table: rows=sim, columns like "V_max|mp1", "A_max|mp3", ...
    long_df = data
    # Optional: make sure variables are numeric
    for c in variable_names:
        long_df[c] = pd.to_numeric(long_df[c], errors='coerce')

    wide_all = (
        long_df
        .set_index(['simulation', 'h'])[variable_names]
        .stack()
        .rename('value')
        .rename_axis(index=['simulation', 'h', 'var'])
        .reset_index()
        .pivot_table(index='simulation',
                     columns=['var', 'h'],
                     values='value',
                     aggfunc='mean')
    )

    wide_all.columns = [f"{var}|h{h}" for var, h in wide_all.columns]
    corr_all = wide_all.corr(method=corr_type)  # or method='pearson'

    return corr_all, measure_points

def corr_per_var_per_mp(corr_all, variable_name='u'):
    # Select labels
    cols = [c for c in corr_all.columns if c.startswith(f"{variable_name}|")]
    # Square submatrix
    corr_var = corr_all.loc[cols, cols]

    arr = corr_var.to_numpy()
    corr_var_mp = np.diag(arr, k=-1)  # just below main diagonal
    return corr_var_mp


def find_cases_index(wind_type, soil_type, base, with_fvd=True):
    '''
    Input example:
    wind_type = 'hurricane'   # ['hurricane', 'extra tropical wind']
    with_fvd = True           # [True, False]
    soil_type = 'hard'        # ['soft', 'hard']
    base = 44                # [22, 44]
    '''
    # map inputs to the folder text used in cases_list
    wind_map = {
        'hurricane': 'Cancun (hurricane cat 3)',
        'extra tropical wind': 'Huixquilucan (extra tropical wind)'
    }
    soil_map = {
        'soft': 'Soft soil',
        'hard': 'Hard rock'
    }

    matches = [
        c for c in cases_list
        if wind_map[wind_type] in c[1]
           and ("With FVDs" if with_fvd else "Without FVDs") in c[1]
           and soil_map[soil_type] in c[1]
           and f"Wind (B = {base} m)" in c[1]
    ]

    case_numbers = [c[0] for c in matches]
    return case_numbers



def fit_dist_above_threshold(values, threshold, dist):
    """
    Fit a SciPy continuous distribution to values >= threshold.
    Returns fitted params, sorted tail data, and exceedance probability.
    """
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]

    x_tail = x[x >= threshold]

    if x_tail.size < 5:
        raise ValueError("Not enough data above threshold to fit distribution.")

    params = dist.fit(x_tail)

    p_exceed = x_tail.size / x.size

    return params, np.sort(x_tail), p_exceed


def empirical_survival(values):
    """
    Empirical survival function with plotting positions that avoid zero.
    """
    x = np.sort(np.asarray(values, dtype=float))
    x = x[np.isfinite(x)]

    n = len(x)
    ranks = np.arange(1, n + 1)

    # Survival plotting position
    sf = (n - ranks + 1) / (n + 1)

    return x, sf


def get_data_for_bn(data, variables_for_bn):
    # NOTE: u vs d correlation is very close to 1, we should discard u since d (drift is more relevant for structural damage)
    # is more interpretable and has a more direct relation with the other variables (e.g. acceleration, velocity, wind) than u (displacement).
    # u_37 (roof displacement) will be conserved as to have an insigth of the global behavior of the building
    # velocity will be discarded and only a_rms conserved
    # variables_for_bn = ['h', 'w', 'a_rms', 'a', 'd','u'] # only roof displacement
    N_FLOORS = 37
    data_for_bn = data[variables_for_bn]

    h, dff = zip(*list(data_for_bn.groupby('h')))
    # rename each column of df to the corresponding value of h
    dff = [df_i.drop(columns=['h']).reset_index(drop=True) for df_i in dff]
    for i in range(len(dff)):
        dff[i].columns = [f"{col}_{i + 1}" for col in dff[i].columns]

    # Merge all grouped DataFrames side-by-side (same 2500-row index).
    data_for_bn = pd.concat(dff, axis=1)
    del dff
    # drop columns with u except for the roof (u_37)
    data_for_bn = data_for_bn.drop(columns=[f'u_{i}' for i in range(1, N_FLOORS)])
    return data_for_bn
