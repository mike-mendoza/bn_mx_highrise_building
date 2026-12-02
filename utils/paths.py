import pathlib

ROOTDIR = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOTDIR / "bn_data"
print(ROOTDIR)

# Matlab Delft blue I/O
#ANALYSIS_DIR = ROOTDIR / "Analysis cases" # This is where the individual case matlab files are located
# SIMULATION_RESULTS_DIR = ROOTDIR / "simulation_tools" / "case_results"  # this is where the cluster Delft blue results are located

ANALYSIS_DIR = pathlib.Path(r"C:\Users\mendozalugoma\OneDrive\mac_windows_share_folder\BN_ivan\Analysis cases") # This is where the individual case matlab files are located
SIMULATION_RESULTS_DIR = pathlib.Path(r"C:\Users\mendozalugoma\OneDrive\mac_windows_share_folder\BN_ivan\case_results")