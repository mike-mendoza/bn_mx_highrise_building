##
# This script explore the Delftblue results form _run_01_prepare_sim_data.py. It performs correlation analysis and distribution fitting for the building response data.
#NOTE: This script is not working any more since the raw data has been deleted
#NOTE: THE DATA IS ALREADY PREPARED AND STORED IN THE bn_data FOLDER. THIS SCRIPT IS NOT NEEDED ANY MORE.

import pandas as pd
import pathlib
import pyvinecopulib as pv
import numpy as np
import matplotlib.pyplot as plt

from itertools import combinations
from scipy.stats import genextreme, gumbel_r, genpareto

from utils.paths import ROOTDIR, SIMULATION_RESULTS_DIR,ANALYSIS_DIR
from helpers.explore_data_helper import (list_case_indices, get_data, get_all_correlations,
                                         corr_per_var_per_mp, fit_dist_above_threshold,
                                         empirical_survival)

BNDATA_PATH  = ROOTDIR / 'bn_data'
BNDATA_PATH.mkdir(parents=True, exist_ok=True)

##example one case
cases_list = list_case_indices(root_path=ANALYSIS_DIR)
cases_list = [(i, str(pathlib.Path(path).relative_to(ANALYSIS_DIR)))
    for i, path in cases_list]


case_number = 1
which_results = 'wind_concomitant'
case_name = cases_list[case_number][1]
print(f"Exploring case number {case_number}: {case_name}")

RESULTS_CASE_PATH = SIMULATION_RESULTS_DIR / f"case_{case_number}"
data = get_data(RESULTS_CASE_PATH,
             which_results = which_results ,
             add_rms = True)
measure_points = data['h'].unique()

## Correlations all
variables_dict = {"w": "wind speed", "a_rms": "RMS acceleration", "v": "velocity", "a": "acceleration", "d": "drift", "u": "displacement"}
variable_names = ['w', 'a_rms', 'v', 'a', 'd','u']
all_mps = False # all measuring points
measure_point_index = -1
if all_mps:
    corr = data[variable_names].corr(method="spearman")
else:
    subset = data[data['h'] == measure_points[measure_point_index]]
    corr = subset[variable_names].corr(method="spearman")

plt.figure(figsize=(6, 4))
im = plt.imshow(corr, cmap="coolwarm", vmin=-1, vmax=1)
plt.colorbar(im, label="Spearman rank correlation")
plt.xticks(range(len(corr.columns)), corr.columns, rotation=45, ha="right")
plt.yticks(range(len(corr.index)), corr.index)
for i in range(len(corr.index)):
    for j in range(len(corr.columns)):
        plt.text(j, i, f"{corr.iloc[i, j]:.2f}",
                 ha="center", va="center", color="black", fontsize=8)
plt.title(f"Correlation Heatmap at height {measure_points[measure_point_index]} m\n{case_name}" if not all_mps else f"Correlation Heatmap (all measure points)\n{case_name}")
plt.tight_layout()
plt.show()

# combination of variables
var_combinations = list(combinations(variable_names, 2))
# compute Spearman correlation per measure point for each variable pair
corr_per_mp_per_pair = {}
for var_one, var_two in var_combinations:
    pair_corr = []
    for mp in measure_points:
        subset = data[data['h'] == mp]
        pair_corr.append(subset[[var_one, var_two]].corr(method='spearman').iloc[0, 1])
    corr_per_mp_per_pair[(var_one, var_two)] = np.array(pair_corr)

# tabular view: rows=measure points, cols=variable pairs
corr_per_mp_per_pair_df = pd.DataFrame(
    {f"{v1}|{v2}": vals for (v1, v2), vals in corr_per_mp_per_pair.items()},
    index=measure_points,
)

#make a plot of al variables in cor_per_mp
plt.figure(figsize=(6, 4))
for c in corr_per_mp_per_pair_df.columns:
    plt.plot( corr_per_mp_per_pair_df[c], corr_per_mp_per_pair_df.index.values,label=c, linestyle='dashed')
plt.ylabel("Height [m]")
plt.xlabel("Spearman correlation" )
plt.title(f"Correlation of variables across building height\n{case_name}")
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.legend()
plt.show()


## correlations per mp
variable_name = 'd'
corr_all,measure_points = get_all_correlations(data, corr_type='spearman')
corr_var = corr_per_var_per_mp(corr_all, variable_name='u')

plt.figure(figsize=(6, 4))
plt.plot(corr_var, measure_points[1:], linestyle='dashed')
plt.xlabel("Spearman correlation" )
plt.ylabel("Heigth [m]")
plt.title(f"Auto-correlation of variables across building height\n{variables_dict[variable_name]}")
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.show()

variable_name_one = 'u'
variable_name_two = 'd'

col_col = [(f"{variable_name_one}|h{i}",f"{variable_name_two}|h{i}") for i in measure_points]
corr_two_var = [corr_all.loc[*cc] for cc in col_col]

plt.figure(figsize=(6, 4))
plt.plot(corr_two_var, measure_points, linestyle='dashed')
plt.xlabel("Spearman correlation" )
plt.ylabel("Height [m]")
plt.xlim(-1,1)
plt.title(f"Correlation of variables across building height {variables_dict[variable_name_one]} vs {variables_dict[variable_name_two]}")
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.show()
## distribution per mp
variable_name = 'a_rms'
measure_points = data['h'].unique()
mp_index= -1
h = measure_points[mp_index]
plt.figure(figsize=(6, 4))
subset = data[data['h'] == h]
plt.hist(subset[variable_name],
         bins=20,
         alpha=0.5,
         edgecolor='black',
         label=f'h{h}m')
plt.xlabel(variable_name)
plt.ylabel("Frequency")
plt.title(f"Distribution of {variables_dict[variable_name]} at {h} m")
plt.legend()
plt.show()

## Plying with distribution fits
distribution = gumbel_r
threshold = subset[variable_name].quantile(0.95)

params, x_tail, p_exceed = fit_dist_above_threshold(
    subset[variable_name],
    threshold,
    distribution
)

# Plot only the tail fit where it is valid
xx = np.linspace(threshold, subset[variable_name].max() * 1.2, 300)

# Conditional survival of fitted tail distribution
sf_conditional = distribution.sf(xx, *params)

# Convert conditional tail fit to unconditional survival
sf_unconditional = p_exceed * sf_conditional

x_emp, sf_emp = empirical_survival(subset[variable_name])

plt.figure(figsize=(8, 6))

plt.semilogy(x_emp, sf_emp, '.', label='data')
plt.semilogy(xx, sf_unconditional, '-', label=f'{distribution.name} tail fit')

plt.axvline(threshold, linestyle='--', linewidth=1, label='threshold')

plt.ylim(1e-7, 2)
plt.xlabel(variable_name)
plt.ylabel('1 - CDF')
plt.legend()
plt.grid(True, which='both', alpha=0.3)
plt.show()



## Pair plots per mp
mp_index= -1
sim_no = 1
uniform_space = True
subsetdata = data[data['h']==measure_points[mp_index] ].reset_index()
#subsetdata = data[data['simulation']==f'sim_no_{sim_no}'].reset_index()
subsetdata = subsetdata[['w','v','a','u']]
num_vars = subsetdata.shape[1]

fig, axes = plt.subplots(num_vars, num_vars, figsize=(8, 8))
for i in range(num_vars):
    for j in range(num_vars):
        if uniform_space:
            uv = pv.to_pseudo_obs(np.array([subsetdata.iloc[:, j], subsetdata.iloc[:, i]]).T)
        if i == j:
            # Diagonal: histogram
            if uniform_space:
                axes[i, j].hist(uv[:, 0], bins=15, color='silver', edgecolor='gray')
            else:
                axes[i, j].hist(subsetdata.iloc[:, i], bins=15, color='silver', edgecolor='gray')
            axes[i, j].set_xlabel(subsetdata.columns[i])
            axes[i, j].set_ylabel('Frequency')
        elif i > j:
            # Bottom triangle: scatter plot
            if uniform_space:
                axes[i, j].plot(uv[:, 0], uv[:, 1], '.')
                x = uv[:, 0]
                y = uv[:, 1]
            else:
                axes[i, j].plot(subsetdata.iloc[:, i], subsetdata.iloc[:, j], '.')
                x = data.iloc[:, i]
                y = data.iloc[:, j]

            axes[i, j].set_xlabel(subsetdata.columns[j])
            axes[i, j].set_ylabel(subsetdata.columns[i])
            # Calculate correlation
            correlation = np.corrcoef(x, y)[0, 1]
            # Display correlation on the plot
            axes[i, j].text(0.5, 0.9, f'Corr: {correlation:.2f}',
                            transform=axes[i, j].transAxes,
                            ha='center', fontsize=8, color='k',
                            bbox=dict(facecolor='white', edgecolor='k',
                                      boxstyle='round,pad=0.3',
                                      alpha=0.7))
        else:
            # Upper triangle: hide the axes
            axes[i, j].set_visible(False)
plt.tight_layout()
# plt.savefig(os.path.join(main_path,f'pair_plot_{"uniform_" if uniform_space else ""}level_{level}.png'), dpi=300)
plt.show()


## ------- check multiple cases
SIMULATION_RESULTS_DIR = SIMULATION_RESULTS_DIR

cases_list = list_case_indices(root_path=None)
cases_list = [(c[0],c[1].split("Analysis cases/", 1)[1]) for c in cases_list]

which_results = 'concomitant' #max or concomitant
location = 'Cancun' #["Cancun", "Huixquilucan"]
with_fvds = True #[True, False]
soil_type = 'Hard' #["Hard rock", "Soft soil"]

case_numbers = [
    c[0] for c in cases_list
    if location in c[1]
    and ("With FVDs" if with_fvds else "Without FVDs") in c[1]
    and soil_type in c[1]
]
case_numbers = list(range(1,33))
data = []
for case_number in case_numbers:
    RESULTS_CASE_PATH = SIMULATION_RESULTS_DIR / f"case_{case_number}"
    DATA_CASE_PATH = RESULTS_CASE_PATH / f"{'max_results_all' if which_results == 'max' else 'max_concomitant_results_all'}"
    data.append(get_data(DATA_CASE_PATH, which_results))


corr_all,measure_points = zip(*[get_all_correlations(d, corr_type='spearman') for d in data])

##
variable_name_one = 'd'
variable_name_two = 'a'

col_col = [(f"{variable_name_one}|h{i}",f"{variable_name_two}|h{i}") for i in measure_points[0]]
corr_two_var = [[c.loc[*cc] for cc in col_col] for c in corr_all]

plt.figure(figsize=(8, 6))
for i in range(len(corr_two_var)):
    plt.plot(corr_two_var[i], measure_points[0],
             linestyle='dashed',
             label = cases_list[case_numbers[i]-1][1])
plt.xlabel("Spearman correlation" )
plt.ylabel("Measure point [m]")
plt.xlim(-1,1)
plt.title(f'{variable_name_one} vs {variable_name_two}')
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.legend(fontsize=8)
plt.show()

##
#NOTE: speed will not be included into the BN analysis
