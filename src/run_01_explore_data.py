##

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
PRIMARY_VARIABLE = 'wind'
N_FLOORS = 37

##example one case
cases_list = list_case_indices(root_path=ANALYSIS_DIR)
cases_list = [(i, str(pathlib.Path(path).relative_to(ANALYSIS_DIR)))
    for i, path in cases_list]


case_number = 1
which_results = 'wind_concomitant'
case_name = cases_list[case_number][1]
print(f"Exploring case number {case_number}: {case_name}")

RESULTS_CASE_PATH = SIMULATION_RESULTS_DIR / f"case_{case_number}"
data = pd.read_csv(BNDATA_PATH / f"case_{case_number}"/ f"data_case_{case_number}_{PRIMARY_VARIABLE}_concomitant.csv")

measure_points = list(range(1, N_FLOORS + 1))

## Correlations all
variables_dict = {"w": "wind speed", "a_rms": "RMS acceleration", "a": "acceleration", "d": "drift", "u": "displacement"}
variable_names = ['w', 'a_rms', 'a', 'd']
level  = 20 #1,2,3,4,5,6,7,8,None

##
if level is not None:
    variables_names = [c for c in data.columns if f'_{level}' in c]
    corr = data[variables_names].corr(method="spearman")
else:
    #vertical stack all levels of each variable into a single column for correlation analysis
    stacked_data = pd.DataFrame()
    for var in variable_names:
        var_cols = [c for c in data.columns if c.startswith(var)]
        stacked_data[var] = data[var_cols].stack().reset_index(drop=True)
    variable_names = list(stacked_data.columns)
    corr = stacked_data.corr(method="spearman")


plt.figure(figsize=(6, 4))
im = plt.imshow(corr, cmap="coolwarm", vmin=-1, vmax=1)
plt.colorbar(im, label="Spearman rank correlation")
plt.xticks(range(len(corr.columns)), corr.columns, rotation=45, ha="right")
plt.yticks(range(len(corr.index)), corr.index)
for i in range(len(corr.index)):
    for j in range(len(corr.columns)):
        plt.text(j, i, f"{corr.iloc[i, j]:.2f}",
                 ha="center", va="center", color="black", fontsize=8)
plt.title(f"Correlation Heatmap at level {level}\n{case_name}" if level is not None else f"Correlation Heatmap (all levels)\n{case_name}")
plt.tight_layout()
plt.show()

## complete correlation matrix for all variables and all measure points
variable_names = ['w', 'a_rms', 'a', 'd']

cols = [
    f'{var}_{mp}'
    for var in variable_names
    for mp in range(1, N_FLOORS + 1)
] + ['u_37']

R_s = data[cols].corr(method='spearman')

fig, ax = plt.subplots(figsize=(8, 7))

im = ax.imshow(
    R_s,
    cmap='RdBu_r',
    vmin=-1,
    vmax=1,
    interpolation='nearest'
)

# Variable block boundaries
for i in range(1, len(variable_names) + 1):
    pos = i * N_FLOORS - 0.5
    ax.axhline(pos, color='black', linewidth=0.8)
    ax.axvline(pos, color='black', linewidth=0.8)

# Variable labels
ticks = [
    i * N_FLOORS + (N_FLOORS - 1) / 2
    for i in range(len(variable_names))
] + [len(cols) - 1]

labels = variable_names + ['u_37']

ax.set_xticks(ticks, labels)
ax.set_yticks(ticks, labels)

fig.colorbar(im, ax=ax, label='Spearman correlation')

ax.set_title(f'Complete spatial dependence matrix\n{case_name}')

plt.tight_layout()
plt.show()
##
# combination of variables
var_combinations = list(combinations(variable_names, 2))
# compute Spearman correlation per measure point for each variable pair
corr_per_mp_per_pair = {}
for var_one, var_two in var_combinations:
    pair_corr = []
    for mp in range(1, N_FLOORS + 1):
        # subset = data[data['h'] == mp]
        pair_corr.append(data[[f'{var_one}_{mp}', f'{var_two}_{mp}']].corr(method='spearman').iloc[0, 1])
    corr_per_mp_per_pair[(var_one, var_two)] = np.array(pair_corr)

# tabular view: rows=measure points, cols=variable pairs
corr_per_mp_per_pair_df = pd.DataFrame(
    {f"{v1}|{v2}": vals for (v1, v2), vals in corr_per_mp_per_pair.items()},
    index=measure_points,
)

#plot of al variables in cor_per_mp
plt.figure(figsize=(6, 4))
for c in corr_per_mp_per_pair_df.columns:
    plt.plot( corr_per_mp_per_pair_df[c], corr_per_mp_per_pair_df.index.values,label=c, linestyle='dashed')
plt.ylabel("Height [m]")
plt.xlabel("Spearman correlation" )
plt.title(f"Correlation of variables across building height\n{case_name}")
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.legend()
plt.show()

##autocorrelation of each variable across building height
# Reference floor
ref_mp = 1
# Compute Spearman autocorrelation across building height
autocorr_per_mp = {}
for var in variable_names:
    var_corr = []

    for mp in range(1, N_FLOORS + 1):
        corr = data[f'{var}_{ref_mp}'].corr(
            data[f'{var}_{mp}'], method='spearman'
        )
        var_corr.append(corr)

    autocorr_per_mp[var] = np.array(var_corr)

# Tabular view: rows = measure points, cols = variables
autocorr_per_mp_df = pd.DataFrame(
    autocorr_per_mp,
    index=measure_points,
)

# Plot
plt.figure(figsize=(6, 4))

for c in autocorr_per_mp_df.columns:
    plt.plot(
        autocorr_per_mp_df[c],
        autocorr_per_mp_df.index.values,
        label=c,
        linestyle='dashed'
    )

plt.ylabel("Height [m]")
plt.xlabel("Spearman autocorrelation")
plt.title(f"Autocorrelation across building height\n{case_name}")
plt.xlim(-1.05, 1.05)
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.legend()
plt.tight_layout()
plt.show()

##
#spatial autocorrelation per variable
autocorr_per_lag = {}

for var in variable_names:
    var_corr = []

    for lag in range(N_FLOORS):
        lag_corr = []

        for mp in range(1, N_FLOORS - lag + 1):
            corr = data[f'{var}_{mp}'].corr(
                data[f'{var}_{mp + lag}'],
                method='spearman'
            )
            lag_corr.append(corr)

        var_corr.append(np.nanmean(lag_corr))

    autocorr_per_lag[var] = np.array(var_corr)

# Vertical separation (assuming equally spaced floors)
floor_height = np.mean(np.diff(measure_points))
height_lags = np.arange(N_FLOORS) * floor_height

# Tabular view
autocorr_per_lag_df = pd.DataFrame(
    autocorr_per_lag,
    index=height_lags,
)

# Plot
plt.figure(figsize=(6, 4))

for c in autocorr_per_lag_df.columns:
    plt.plot(
        autocorr_per_lag_df.index.values,
        autocorr_per_lag_df[c],
        label=c,
        linestyle='dashed',
        marker='o',
        markersize=3
    )

plt.xlabel("Vertical separation [m]")
plt.ylabel("Spearman autocorrelation")
plt.title(f"Spatial autocorrelation of variables\n{case_name}")
plt.ylim(-1.05, 1.05)
plt.axhline(0, color='gray', linewidth=0.8)
plt.grid(linestyle='--', color='gray', alpha=0.3)
plt.legend()
plt.tight_layout()
plt.show()
##
partial_corr = []

for mp in range(1, N_FLOORS + 1):

    cols = [f'w_{mp}', f'a_{mp}', f'd_{mp}']

    R = data[cols].dropna().corr(method='spearman')

    r_wa = R.iloc[0, 1]
    r_wd = R.iloc[0, 2]
    r_ad = R.iloc[1, 2]

    r_wa_d = (
        (r_wa - r_wd * r_ad)
        / np.sqrt((1 - r_wd**2) * (1 - r_ad**2))
    )

    partial_corr.append(r_wa_d)

plt.figure(figsize=(6, 4))

plt.plot(
    corr_per_mp_per_pair_df['w|a'],
    measure_points,
    '--',
    label=r'$\rho_{w,a}$'
)

plt.plot(
    partial_corr,
    measure_points,
    '--',
    label=r'$\rho_{w,a\mid d}$'
)

plt.axvline(0, color='gray', linewidth=0.8)
plt.xlabel("Spearman correlation")
plt.ylabel("Floor")
plt.title(f"Marginal and partial rank correlation\n{case_name}")
plt.xlim(-1, 1)
plt.grid(linestyle='--', alpha=0.3)
plt.legend()
plt.tight_layout()
plt.show()
## distribution per level
level = 20
variable_name = 'd'
plt.figure(figsize=(6, 4))
subset =data[f'{variable_name}_{level}'].copy()
plt.hist(subset,
         bins=20,
         alpha=0.5,
         edgecolor='black',
         label=f'{level} level')
plt.xlabel(variable_name)
plt.ylabel("Frequency")
plt.title(f"Distribution of {variables_dict[variable_name]} at {level} level")
plt.legend()
plt.show()

## Plying with distribution fits
distribution = gumbel_r
threshold = subset.quantile(0.95)

params, x_tail, p_exceed = fit_dist_above_threshold(
    subset,
    threshold,
    distribution
)

# Plot only the tail fit where it is valid
xx = np.linspace(threshold, subset.max() * 1.2, 300)

# Conditional survival of fitted tail distribution
sf_conditional = distribution.sf(xx, *params)

# Convert conditional tail fit to unconditional survival
sf_unconditional = p_exceed * sf_conditional

x_emp, sf_emp = empirical_survival(subset)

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
level  = 37
uniform_space = True
subsetdata = data[[f"{var}_{level}" for var in variable_names]]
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



