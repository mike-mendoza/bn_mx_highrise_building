# GCBN Highrise building

Python scripts for preparing Delft Blue simulation results and running Bayesian network analysis for the high-rise building study.
32 cases were simulated with Delft Blue, and the results were processed to create a dataset for Bayesian network analysis.

The 32 cases correspond to 8 buildings with 4 sides each.

## Scripts in `src`

- `_run_01_prepare_sim_data.py`: collects raw simulation outputs and prepares them for analysis.
- `_run_02_explore_sim_results.py`: explores correlations and fits simple distributions to the results.
- `_run_03_make_bn_dataset.py`: builds the CSV files used by the Bayesian network scripts.

**NOTE**: The above three scripts are not working any more since the raw data has been deleted. The data is already prepared and stored in the `bn_data` folder. These scripts are not needed any more.

---
- `run_01_explore_data.py`: explores the prepared dataset and plots distributions and correlations.
- `run_02_prob_of_exc.py`: checks probability of exceedance for drift and acceleration.
- `run_03_gcbn.py`: creates and evaluates the Gaussian Bayesian network workflow.
- `run_04_analysis.py`: compares Bayesian network correlation matrices and plots pairwise data.

## Main Python files

- `utils/paths.py`: project path definitions.
- `utils/constants.py`: global constants used by the scripts.
- `utils/print_project_tree.py`: prints the repository tree.
- `src/helpers/*.py`: shared helper functions for data prep, exploration, and analysis.
- `tools/py_banshee/*.py`: small Bayesian network utilities for plotting, sampling, prediction, and correlation tools.

## Notes

- Generated data is stored in `bn_data/`.
- Raw simulation results are expected under the configured simulation folders.
