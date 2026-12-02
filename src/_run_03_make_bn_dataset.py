# This script retrive the Delft blue results and prepare the data for Bayesian network analysis.
#NOTE: This script is not working any more since the raw data has been deleted
#NOTE: THE DATA IS ALREADY PREPARED AND STORED IN THE bn_data FOLDER. THIS SCRIPT IS NOT NEEDED ANY MORE.

##
import pandas as pd
from pathlib import Path

from utils.paths import ROOTDIR, SIMULATION_RESULTS_DIR,ANALYSIS_DIR
from helpers.explore_data_helper import list_case_indices, get_data, get_data_for_bn

## get the list of cases info
BNDATA_PATH  = ROOTDIR / 'bn_data'
BNDATA_PATH.mkdir(parents=True, exist_ok=True)

cases_list = list_case_indices(root_path=ANALYSIS_DIR)
cases_list = [
    (i, str(Path(path).relative_to(ANALYSIS_DIR)))
    for i, path in cases_list
]

df_cases = pd.DataFrame(cases_list, columns=["case_number", "case_path"])

# Split the path into its components
path_cols = df_cases["case_path"].str.split("\\\\", expand=True)

path_cols.columns = [
    "location",
    "dampers",
    "soil",
    "wind_case",
    "vibration"
]

df_cases = pd.concat(
    [df_cases.drop(columns="case_path"), path_cols],
    axis=1
)

df_cases["building_label"] = (df_cases.index  // 4) + 1

#df_cases.to_csv(BNDATA_PATH / "cases_list_info.csv", index=False)
##example one case
case_number = 1
variables_for_bn = ['h', 'w', 'a_rms', 'a', 'd','u']

which_results = 'drift_concomitant'

RESULTS_CASE_PATH = SIMULATION_RESULTS_DIR / f"case_{case_number}"
data = get_data(RESULTS_CASE_PATH,
             which_results = which_results ,
             add_rms = True)

#data for bns
data_for_bn = get_data_for_bn(data, variables_for_bn)
#data_for_bn.to_csv(BNDATA_PATH / f"data_case_{case_number}_{which_results}.csv", index=False)

measure_points = data['h'].unique()

## get data for bn for all cases
variables_for_bn = ['h', 'w', 'a_rms', 'a', 'd','u']
results_types = ['wind_concomitant', 'acc_concomitant','drift_concomitant', 'disp_concomitant']
for i in range(1,len(cases_list)+1):
    case_number = i
    RESULTS_CASE_PATH = SIMULATION_RESULTS_DIR / f"case_{case_number}"
    BN_DATAPATH_CASE = ROOTDIR / 'bn_data' / f"case_{case_number}"
    BN_DATAPATH_CASE.mkdir(parents=True, exist_ok=True)

    for results_type in results_types:
        which_results = results_type
        data = get_data(RESULTS_CASE_PATH,
                        which_results=which_results,
                        add_rms=True)
        # data for bns
        data_for_bn = get_data_for_bn(data, variables_for_bn)
        data_for_bn.to_csv(BN_DATAPATH_CASE / f"data_case_{case_number}_{which_results}.csv", index=False)
    print(f"Case {case_number} processed and saved for BN.")