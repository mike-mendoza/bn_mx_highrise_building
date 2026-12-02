#this script retrieves the raw data simulation Delft blue results and prepares the data for Bayesian network analysis. It aggregates the results from multiple simulations, prepares the data for further analysis, and cleans up the original simulation folders.
#NOTE: This script is not working any more since the raw data has been deleted
#NOTE: THE DATA IS ALREADY PREPARED AND STORED IN THE bn_data FOLDER. THIS SCRIPT IS NOT NEEDED ANY MORE.

from utils.paths import  SIMULATION_RESULTS_DIR
from helpers.prepare_sim_data_helper import  aggregate_results, delete_simulation_folders, prepare_data

SIMULATION_PREFIX = "sim_no_"
MAX_RESULTS_DIR = "max_results"
MAX_CONCOMITANT_RESULTS_DIR = "max_concomitant_results"
OUTPUT_ROOT_DIR = "results"
STACKED_MAX_RESULTS_DIR = "max_results_all"
STACKED_MAX_CONCOMITANT_RESULTS_DIR = "max_concomitant_results_all"

## main
case_number = 1
which_results = "max"  # "max" or "max_concomitant"

simulation_results_path = SIMULATION_RESULTS_DIR

data_case_path = simulation_results_path / f"case_{case_number}"
results_folder = data_case_path / OUTPUT_ROOT_DIR / (
    STACKED_MAX_RESULTS_DIR
    if which_results == "max"
    else STACKED_MAX_CONCOMITANT_RESULTS_DIR
)
output_name = f"{which_results}_results_all.csv"

if not results_folder.exists():
    simulation_count, _, _ = aggregate_results(data_case_path)
    print(f"Stacked {simulation_count} simulations into results.")

final_file = prepare_data(results_folder, output_name)

if final_file is not None and final_file.exists():
    delete_simulation_folders(data_case_path)
    print(f"Created: {final_file}")
    print("Original simulation folders deleted.")
else:
    print("Nothing to merge.")