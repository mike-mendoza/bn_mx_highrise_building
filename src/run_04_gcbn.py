##
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
# matplotlib.use("QtAgg")
from scipy.stats import weibull_min

from utils.paths import ROOTDIR
sys.path.insert(0, str(ROOTDIR/ "tools"))

from helpers.gcbn_helper import ecdf, construct_bn_structure

from py_banshee.rankcorr import bn_rankcorr
from py_banshee.bn_plot import bn_visualize
from py_banshee.d_cal import gaussian_distance
from py_banshee.prediction import inference, conditional_margins_hist
from py_banshee.sample_bn import generate_samples

from utils.constants import  N_FLOORS, ACCEL_MAX_NTC_CDMX, DRIFT_MAX_NTC_CDMX

plt.rc("font", family="serif", size=10)
BNDATA_PATH  = ROOTDIR / 'bn_data'
cases_info  = pd.read_csv(BNDATA_PATH / "cases_list_info.csv")
##
case_number = 30
row = cases_info.loc[cases_info["case_number"] == case_number].iloc[0]
case_name = " - ".join(row.drop("case_number").astype(str))

which_variable = 'disp' #chose: 'drift', 'acc', 'disp', 'wind'
data = pd.read_csv(BNDATA_PATH / f"case_{case_number}"/ f"data_case_{case_number}_{which_variable}_concomitant.csv")
nflors = N_FLOORS

## check standard requiremnts for the building
drift = data[[c for c in data.columns if c.startswith('d')]]
accel = data[[c for c in data.columns if c.startswith('a') and not c.startswith('a_rms')]]
prob_exceedance = (drift > DRIFT_MAX_NTC_CDMX).mean()

plt.figure()
for c in drift.columns:
    x,y = ecdf(drift[c])
    plt.semilogy(x,1-y, '.')
plt.vlines(DRIFT_MAX_NTC_CDMX, 1e-4, 1, colors='r', linestyles='dashed', label='Max Drift NTC CDMX')
plt.xlabel('drift')
plt.ylabel('1-ECDF')
plt.legend()
plt.title('ECDF of drift values')
plt.show()

floors = range(1,N_FLOORS+1)
plt.figure(figsize=(8, 3))
plt.plot(floors, prob_exceedance.values,"o--")
plt.xlabel("Floor")
plt.ylabel("Probability of exceedance")
plt.xticks(floors[::2])
plt.ylim(0,1)
plt.title(f"Probability of exceedance per floor for drift\n max at floor {prob_exceedance.idxmax()} = {prob_exceedance.max():.3f}")
plt.tight_layout()
plt.show()

plt.figure()
for c in accel.columns:
    x,y = ecdf(accel[c])
    plt.semilogy(x,1-y, '.')
plt.vlines(ACCEL_MAX_NTC_CDMX, 1e-4, 1, colors='r', linestyles='dashed', label='Max Acceleration NTC CDMX')
plt.xlabel('acceleration')
plt.ylabel('1-ECDF')
plt.legend()
plt.title('ECDF of acceleration values')
plt.show()


prob_exceedance = (accel > ACCEL_MAX_NTC_CDMX).mean()

plt.figure(figsize=(8, 3))
plt.plot(floors, prob_exceedance.values,"o--")
plt.xlabel("Floor")
plt.ylabel("Probability of exceedance")
plt.xticks(floors[::2])
plt.ylim(0,1)
plt.title(f"Probability of exceedance per floor for acceleration\n max at floor {prob_exceedance.idxmax()} = {prob_exceedance.max():.3f}")
plt.tight_layout()
plt.show()

## Fit dist for one flor example
floor_no = 30
data_floor = data[[c for c in data.columns if c.endswith(f'_{floor_no}')]]
dist = weibull_min

for c in data_floor.columns:
    data_var = data_floor[c].abs()
    x,y = ecdf(data_var)
    #fit
    params = dist.fit(data_var)
    xf = np.linspace(min(data_var), max(data_var)*1.2, 100)
    yf = dist.cdf(xf,*params)
    plt.figure()
    plt.semilogy(x,1-y, '.', label = 'data')
    plt.semilogy(xf,1-yf, '--', label = 'fit')
    plt.xlabel('Value')
    plt.ylabel('Frequency')
    plt.title(f'ECDF for floor {floor_no} {c}')
    plt.legend()
    plt.show()
##
#NOTE: All variables are modeled as 3param weibull distribution for case 30
fitted_distributions = {}
for c in data.columns:
    fitted_distributions[c] = {'dist_type': 'weibull_min',
                 'params' : dist.fit(data[c].abs())}

## Full BN for
custom_node_positions, parents, variable_names, data = construct_bn_structure(data,
                                                                        nflors,
                                                                        include_u_roof = True,
                                                        test_bn_nflors = False)

r = bn_rankcorr(parents, data, var_names=variable_names, is_data=True, plot=True, save_plot=False)

#Plot of the Bayesian Network
#bn_visualize(parents, r, variable_names, node_positions= custom_node_positions, fig_name=f'BN_case_{case_number}', save_plot=False)
##
D_ERC,B_ERC,D_BNRC,B_BNRC = gaussian_distance(
                            r,        # the rank correlation matrix
                            data,     # DataFrame with data
                            450,     # number of samples drawn d-Cal(ERC,NRC)
                            115,      # number of samples drawn d-Cal(NRC,BNRC)
                            300,     # number of iterations to compute CI
                            Plot=True,          # create a plot (0=don't create plot)
                            Type='G',           # take Hellinger distance (default)
                            save_plot=False)  # figure name
## check prediction of the u roof variable using the rest of the variables as conditionalized variables

condition=list(range(len(variable_names)-100)) #conditionalized variables, all except for last 100 vars var (predict)
values = data.iloc[:,condition].to_numpy() # data for conditionalization

F = inference(condition,        # nodes that will be conditionalized
              values,           # information used to conditionalize the
                                # nodes of the NPBN
              r,                # the rank correlation matrix
              data,             # DataFrame with data
              output='mean')    # type of output data


# Evaluation
y_pred = F.squeeze()
y_pred_u = y_pred[:,-1] #u roof
# Fill out the column(s) which are predicted
y_original=data.iloc[:,-1].to_numpy()

# Calculate coefficient of determination
A = (y_pred_u - y_pred_u.mean(axis=0))/y_pred_u.std(axis=0)
B = (y_original - y_original.mean(axis=0))/y_original.std(axis=0)
correlation = (np.dot(B, A.T)/B.shape[0])
R2=correlation**2
print('R2:',R2.round(3))

bins = np.linspace(min(y_original.min(), y_pred_u.min()), max(y_original.max(), y_pred_u.max()), 30)
plt.hist(y_original, bins=bins, alpha=0.5, label='Original')
plt.hist(y_pred_u, bins=bins, alpha=0.5, label='Predicted')
plt.xlabel(variable_names[-1])
plt.ylabel('Density')
plt.title(f'Predicted vs Original Distribution for {variable_names[-1]}')
plt.legend()
plt.show()


## Sample 1 year daily maxima  each sample is one day
no_days = 250
wind_columns = [c for c in data.columns if c.startswith('w')]
index_wind_columns = [i for i, c in enumerate(data.columns) if c.startswith('w')]
percentile_to_cond = .99

condition = index_wind_columns
values = data[wind_columns].quantile(percentile_to_cond).to_numpy().reshape(1,-1)

cond_names = data.columns[condition].tolist()

pred_idx = [i for i in range(data.shape[1]) if i not in condition]
pred_names = data.columns[pred_idx].tolist()

cond_drift = []
for i in range(no_days):
    print(f'Sampling cond day {i+1}')
    F = inference(condition,        # nodes that will be conditionalized
                  values,           # information used to conditionalize the
                                    # nodes of the NPBN
                r,                # the rank correlation matrix
                data,             # DataFrame with data
                empirical_data = False,
                distributions = [fitted_distributions[k]['dist_type'] for k in fitted_distributions.keys()],
                parameters = [fitted_distributions[k]['params'] for k in fitted_distributions.keys()],
                output='mean',
                sample_size = 100
                )    # type of output data

    # Turn F into 2D safely
    F_arr = F.squeeze()
    if F_arr.ndim == 1:
        F_arr = F_arr.reshape(1, -1)
    # 
    # #--test
    # F_arr = F_arr.squeeze()
    # F_df = pd.DataFrame(F_arr.T, columns=pred_names)
    # cond_drift = F_df[drift_columns]
    # #--

    # Label columns with the corresponding variable names
    F_df = pd.DataFrame(F_arr, columns=pred_names)
    drift_columns = [c for c in data.columns if c.startswith('d')]
    cond_drift.append(F_df[drift_columns])

cond_drift = pd.concat(cond_drift).reset_index(drop=True)

DRIFT_MAX_NTC_CDMX = 0.002
ACCEL_MAX_NTC_CDMX = 0.02 * 9.81

plt.figure()
for c in cond_drift.columns:
    x,y = ecdf(cond_drift [c])
    plt.semilogy(x,1-y, '.')
plt.vlines(DRIFT_MAX_NTC_CDMX, 1e-4, 1, colors='r', linestyles='dashed', label='Max Drift NTC CDMX')
plt.xlabel('drift')
plt.ylabel('1-ECDF')
plt.legend()
plt.title('ECDF of drift values')
plt.show()




## Playing with samples
no_days = 250
drift_columns = [c for c in data.columns if c.startswith('d')]
drift_max=[]
no_samples = 1000
for i in range(no_days):
    print(f'Sampling day {i+1}')
    samples = generate_samples(r,no_samples,variable_names,data)
    drift_max.append(samples[drift_columns].max(axis=0).to_numpy())

drift_max = np.array(drift_max)
drift_max.max(0)
DRIFT_MAX_NTC_CDMX = 0.002
ACCEL_MAX_NTC_CDMX = 0.02 * 9.81

plt.figure()
for i in range(N_FLOORS):
    x,y = ecdf(drift_max[:,i])
    plt.semilogy(x,1-y, '.')
plt.vlines(DRIFT_MAX_NTC_CDMX, 1e-4, 1, colors='r', linestyles='dashed', label='Max Drift NTC CDMX')
plt.xlabel('drift')
plt.ylabel('1-ECDF')
plt.legend()
plt.title('ECDF of drift values')
plt.show()



