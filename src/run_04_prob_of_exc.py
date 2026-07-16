##
import sys

import pandas as pd
import matplotlib.pyplot as plt

from utils.paths import ROOTDIR
sys.path.insert(0, str(ROOTDIR/ "tools"))


from utils.constants import  N_FLOORS, ACCEL_MAX_NTC_CDMX, DRIFT_MAX_NTC_CDMX

plt.rc("font", family="serif", size=10)


BNDATA_PATH  = ROOTDIR / 'bn_data'
cases_info  = pd.read_csv(BNDATA_PATH / "cases_list_info.csv")

##
# building_number  = 1
which_variable = 'wind'  # chose: 'drift', 'acc', 'disp', 'wind'
print(f"Using dataset for {which_variable} and concomitants...\n")

var_check = "drift"
print(f"Checking the probability of exceedance of {var_check}...\n")

resp_colors = ["#d53e4fff", "#f46d43ff", "#66c2a5ff", "#3288bdff"]
main_names = []
main_max_prob = []
for building_number in range(1,8+1):
    case_numbers = cases_info['case_number'][cases_info['building_label'] == building_number].tolist()

    building_cases = {}
    for case_number in case_numbers:
        row = cases_info.loc[cases_info["case_number"] == case_number].iloc[0].drop("building_label")
        name =  " - ".join(row.drop("case_number").astype(str))
        data =  pd.read_csv(BNDATA_PATH / f"case_{case_number}"/ f"data_case_{case_number}_{which_variable}_concomitant.csv")
        building_cases[case_number] = {'name': name, 'data': data}

    main_building_name = "-".join(name.split("-")[:3])

    # check standard requiremnts for the building
    floors = range(1,N_FLOORS+1)
    max_prob = []
    names = []

    plt.figure(figsize=(6, 7))
    plt.grid( color='gray', linestyle=':', linewidth=0.5, alpha=0.5, zorder=0)
    for i,case_number in enumerate(building_cases.keys()):
        data = building_cases[case_number]['data']
        name = "-".join(building_cases[case_number]['name'].split("-")[3:]).replace("wind vibrations","wv")
        names.append(name)

        if var_check == "drift":
            drift = data[[c for c in data.columns if c.startswith('d')]]
            prob_exceedance = (drift > DRIFT_MAX_NTC_CDMX).mean()
        elif var_check == "acc":
            accel = data[[c for c in data.columns if c.startswith('a') and not c.startswith('a_rms')]]
            prob_exceedance = (accel > ACCEL_MAX_NTC_CDMX).mean()
        else:
            raise ValueError("Unknown variable check")
        max_prob.append(prob_exceedance.max())
        plt.plot(prob_exceedance.values,floors, "o:" if "44" in name else 's:', color = resp_colors[i], label= f"{name}")
    plt.ylabel("Floor number")
    plt.xlabel("Probability of exceedance")
    plt.yticks(floors[::2])
    plt.ylim(0, N_FLOORS+7)
    plt.xlim(-0.1,1.1)
    plt.title(f"{main_building_name}\n $P({var_check.capitalize()}> {var_check.capitalize()}_{{max}})$")
    plt.legend(frameon=True, loc=1, fontsize=8)
    plt.tight_layout()
    plt.show()

    main_names.append(main_building_name)
    main_max_prob.append(max_prob)

plt.figure(figsize=(10, 7))
for i in range(len(main_names)):
    plt.plot(names, main_max_prob[i], "o--" if "Cancun" in main_names[i] else "s--", label=main_names[i])
plt.ylim(-0.1, 1.1)
plt.ylabel("Max probability of exceedance")
plt.xticks(rotation=90)
plt.title(f"Max $P({var_check.capitalize()}> {var_check.capitalize()}_{{max}})$")
plt.legend(
    loc="upper left",
    bbox_to_anchor=(1.02, 1),
    frameon=True,
    fontsize=8,
)
plt.tight_layout()
plt.show()
##

