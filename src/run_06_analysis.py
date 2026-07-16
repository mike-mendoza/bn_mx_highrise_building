##
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
import pickle
import pyvinecopulib as pv
import itertools

from utils.paths import ROOTDIR
from utils.constants import N_FLOORS
from helpers.analysis_helper import ecdf, extract_and_reverse, get_rank_correlations, compute_rank_matrix

plt.rc("font", family="serif", size=10)


BNDATA_PATH  = ROOTDIR / 'bn_data'

##
case_number = 30
which_variable = 'drift'
data = pd.read_csv(BNDATA_PATH / f"case_{case_number}"/ f"data_case_{case_number}_{which_variable}_concomitant.csv")
nflors = N_FLOORS


##
main_path = os.getcwd()
bns_path = os.path.join(main_path, 'py_scripts', 'GCBNs')
files = os.listdir(bns_path)
bns = []
for bn in files:
    with open(os.path.join(bns_path, bn), 'rb') as file:
        bns.append(pickle.load(file))

# compare correlation matrices
bn_names, rs, var_names = zip(*[(bn['bn_name'], bn['R'], bn['var_names']) for bn in bns])

for i in range(len(rs)):
    plt.figure(figsize=(8, 6))
    plt.imshow(rs[i], cmap='coolwarm', interpolation='nearest', vmin=-1, vmax=1)
    plt.colorbar()  # Show color scale
    plt.title(f'Correlation matrix BN {bn_names[i]}')
    plt.xticks(ticks=np.arange(len(var_names[i]))[::8], labels=var_names[i][::8], rotation=90,
               fontsize=8)  # Set x-axis labels
    plt.yticks(ticks=np.arange(len(var_names[i]))[::8], labels=var_names[i][::8], fontsize=8)  # Set y-axis labels
    plt.show()

#----- sand box mike -----
# var_names[0][172]
# var_names[0][175]
# var_names[0][167]
# var_names[0][164]

# r = pd.DataFrame(rs[0], columns=var_names[0], index=var_names[0])
# a = np.where(rs[0].min(1) == -1)
# # r.min(1) == -1
# # a = bns[0]['data']
# # A = a[['$F_A$-2', '$E_A$-2']]
# # aa = round(a['$F_A$-6'] / a['$E_A$-6'], 5)

##
determinants = [np.linalg.det(r) for r in rs]
ranks = [compute_rank_matrix(r) for r in rs]

combinations = list(itertools.combinations(list(range(len(determinants)))[::2], 2))

# Calculate Frobenius norm of the difference on common variables only (skip mismatched sizes)
for c in combinations:
    metrics = fro_metrics_on_common(c[0], c[1], rs, var_names)
    if metrics is not None:
        print(
            f"Frobenius norm (common {metrics['n_common']} vars) between R {bn_names[c[0]]} - {bn_names[c[1]]}: "
            f"{metrics['fro']} (rms={metrics['rms']:.6f}, rel={metrics['rel']:.6f})"
        )
    else:
        print(f"No common variables to compare between R {bn_names[c[0]]} and {bn_names[c[1]]}")

# Same for the counterpart set (offset by +1)
for c in combinations:
    i1, j1 = c[0] + 1, c[1] + 1
    metrics = fro_metrics_on_common(i1, j1, rs, var_names)
    if metrics is not None:
        print(
            f"Frobenius norm (common {metrics['n_common']} vars) between R {bn_names[i1]} - {bn_names[j1]}: "
            f"{metrics['fro']} (rms={metrics['rms']:.6f}, rel={metrics['rel']:.6f})"
        )
    else:
        print(f"No common variables to compare between R {bn_names[i1]} and {bn_names[j1]}")

# The correaltion matrices are different

## %%  Pair polots
# bntype = 'full'
# bns_full = [bns[i] for i in [0, 2, 4]]
# bns_nloc = [bns[i] for i in [1, 3, 5]]
#
# bns_to_use = bns_full if bntype == 'full' else bns_nloc
# bns_names = [bn['bn_name'] for bn in bns_to_use]
#
# bn_no = 1
# bn = bns_to_use[bn_no]
# df = bn['data']

df = data.copy()

level = 20
uniform_space = True
data = df[[f for f in df.columns if f.endswith(f'_{level}')]]
num_vars = data.shape[1]

fig, axes = plt.subplots(num_vars, num_vars, figsize=(10, 10))
for i in range(num_vars):
    for j in range(num_vars):
        if uniform_space:
            uv = pv.to_pseudo_obs(np.array([data.iloc[:, j], data.iloc[:, i]]).T)
        if i == j:
            # Diagonal: histogram
            if uniform_space:
                axes[i, j].hist(uv[:, 0], bins=15, color='silver', edgecolor='gray')
            else:
                axes[i, j].hist(data.iloc[:, i], bins=15, color='silver', edgecolor='gray')
            axes[i, j].set_xlabel(data.columns[i])
            axes[i, j].set_ylabel('Frequency')
        elif i > j:
            # Bottom triangle: scatter plot
            if uniform_space:
                axes[i, j].plot(uv[:, 0], uv[:, 1], '.')
                x = uv[:, 0]
                y = uv[:, 1]
            else:
                axes[i, j].plot(data.iloc[:, i], data.iloc[:, j], '.')
                x = data.iloc[:, i]
                y = data.iloc[:, j]

            axes[i, j].set_xlabel(data.columns[j])
            axes[i, j].set_ylabel(data.columns[i])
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
##
speed_drag = [None] * len(bns_to_use)
response = [None] * len(bns_to_use)

for i in range(len(bns_to_use)):
    bn_no = i
    bn = bns_to_use[bn_no]
    df = bn['data']

    # Correaltions
    R = pd.DataFrame(data=bn['R'], columns=bn['var_names'])
    R.index = bn['var_names']
    n_floors = int(R.shape[0] / 8)

    # Wind speeds and drag forces
    vdm, vam = extract_and_reverse('$V_D$', bn), extract_and_reverse('$V_A$', bn)
    fdm, fam = extract_and_reverse('$F_D$', bn), extract_and_reverse('$F_A$', bn)

    r_vdm_fdm = get_rank_correlations(vdm, fdm, R)
    r_vam_fam = get_rank_correlations(vam, fam, R)
    r_vdm_vam = get_rank_correlations(vdm, vam, R)
    r_fdm_fam = get_rank_correlations(fdm, fam, R)

    speed_drag[i] = [r_vdm_fdm, r_vam_fam, r_vdm_vam, r_fdm_fam]

    # Maximum responses of the building
    vme, dme, ame = extract_and_reverse('$E_V$', bn), extract_and_reverse('$E_D$', bn), extract_and_reverse('$E_A$', bn)

    # Calculate rank correlations for maximum responses
    r_vme_dme = get_rank_correlations(vme, dme, R)
    r_vme_ame = get_rank_correlations(vme, ame, R)
    r_dme_ame = get_rank_correlations(dme, ame, R)

    response[i] = [r_vme_dme, r_vme_ame, r_dme_ame]

# Plot wind speeds and drag forces
labels = [[f'$r\\;(V_{{D}},F_{{D}})$ GCBN {bns_names[i]}',
           f'$r\\;(V_{{D}},F_{{A}})$ GCBN {bns_names[i]}',
           f'$r\\;(V_{{D}},V_ {{A}})$ GCBN {bns_names[i]}',
           f'$r\\;(F_{{D}},F_{{A}})$ GCBN {bns_names[i]}'] for i in range(len(bns_names))]

markers = [['o', 's', '^', 'P']] * len(bns_names)
colors = ['#02010A', '#058ED9', '#EF6351']

plt.figure(figsize=(5, 8))
plt.grid(True, linestyle='--', alpha=0.2)
# Ensure y-length matches each series and set consistent y-ticks
max_len = max(len(s) for bn_s in speed_drag for s in bn_s)
for i in range(len(bns_to_use)):
    [
        plt.plot(s, range(1, len(s) + 1), marker=c, linestyle='-', linewidth=0.8, label=l, color=colors[i])
        for s, l, c in zip(speed_drag[i], labels[i], markers[i])
    ]
# plt.hlines(0, 0, n_floors, ls='--', color='b')
# plt.hlines(6,0,1,ls='--', color='b')
# plt.xlim(-1.1, 1.1)
plt.legend(fontsize=6)
plt.yticks(range(1, max_len + 1))
plt.ylabel('Location number')
plt.xlabel('Rank correlation (r)')
plt.title('Wind speeds and wind drag forces')
# plt.savefig(os.path.join(main_path,f'loc_corr_plot_bn_{bntype}.png'), dpi=500)
plt.show()

## %%

# Plot maximum responses for all BNs in bns_to_use (robust to differing lengths)
resp_labels = [[
    f"$r\\;(E_{{V}},E_{{D}})$ GCBN {bns_names[i]}",
    f"$r\\;(E_{{V}},E_{{A}})$ GCBN {bns_names[i]}",
    f"$r\\;(E_{{D}},E_{{A}})$ GCBN {bns_names[i]}"
] for i in range(len(bns_names))]
resp_markers = [['o', 's', '^']] * len(bns_names)

plt.figure(figsize=(5, 8))
plt.grid(True, linestyle='--', alpha=0.2)
max_len_resp = max(len(s) for bn_s in response for s in bn_s)
for i in range(len(bns_to_use)):
    for s, l, m in zip(response[i], resp_labels[i], resp_markers[i]):
        plt.plot(s, range(1, len(s) + 1), marker=m, linestyle='-', linewidth=0.8, label=l, color=colors[i])
plt.legend(fontsize=6)
plt.yticks(range(1, max_len_resp + 1))
plt.ylabel('Location number')
plt.xlabel('Rank correlation (r)')
plt.title('Maximum responses of the building')
# plt.savefig(os.path.join(main_path,f'loc_corr_max_resp_bn_{bntype}.png'), dpi=500)
plt.show()

