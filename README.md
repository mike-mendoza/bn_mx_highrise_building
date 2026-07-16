# bn_mx_highrise_building

Python scripts for preparing Delft Blue simulation results and running Bayesian network analysis for the high-rise building study.

## Scripts in `src`

- `run_01_prepare_sim_data.py`: collects raw simulation outputs and prepares them for analysis.
- `run_02_explore_sim_results.py`: explores correlations and fits simple distributions to the results.
- `run_03_make_bn_dataset.py`: builds the CSV files used by the Bayesian network scripts.
- `run_04_prob_of_exc.py`: checks probability of exceedance for drift and acceleration.
- `run_05_gcbn.py`: creates and evaluates the Gaussian Bayesian network workflow.
- `run_06_analysis.py`: compares Bayesian network correlation matrices and plots pairwise data.

## Main Python files

- `utils/paths.py`: project path definitions.
- `utils/constants.py`: global constants used by the scripts.
- `utils/print_project_tree.py`: prints the repository tree.
- `src/helpers/*.py`: shared helper functions for data prep, exploration, and analysis.
- `tools/py_banshee/*.py`: small Bayesian network utilities for plotting, sampling, prediction, and correlation tools.

## Notes

- Generated data is stored in `bn_data/`.
- Raw simulation results are expected under the configured simulation folders.
