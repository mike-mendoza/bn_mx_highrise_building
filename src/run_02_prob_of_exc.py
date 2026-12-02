##
import sys
import pandas as pd
import matplotlib.pyplot as plt
import pyvinecopulib as pv

from utils.paths import ROOTDIR
sys.path.insert(0, str(ROOTDIR/ "tools"))

from utils.constants import  N_FLOORS, ACCEL_MAX_NTC_CDMX, DRIFT_MAX_NTC_CDMX

plt.rc("font", family="serif", size=10)

PRIMARY_VARIABLE = 'wind'  # chose: 'drift', 'acc', 'disp', 'wind'
BNDATA_PATH  = ROOTDIR / 'bn_data'
cases_info  = pd.read_csv(BNDATA_PATH / "cases_list_info.csv")

##
# building_number  = 1
variable_to_check = "acc"

print(f"Using dataset for {PRIMARY_VARIABLE} and concomitants...\n")
print(f"Checking the probability of exceedance of {variable_to_check}...\n")

all_building_data = []
for building_number in range(1,8+1):
    case_numbers = cases_info['case_number'][cases_info['building_label'] == building_number].tolist()

    building_cases = {}
    for case_number in case_numbers:
        row = cases_info.loc[cases_info["case_number"] == case_number].iloc[0].drop("building_label")
        name =  " - ".join(row.drop("case_number").astype(str))
        data =  pd.read_csv(BNDATA_PATH / f"case_{case_number}"/ f"data_case_{case_number}_{PRIMARY_VARIABLE}_concomitant.csv")
        building_cases[case_number] = {'name': name, 'data': data}

    all_building_data.append(building_cases)

# One row per original sample and building-side case. Keep every response
# column (including its floor suffix) and attach the full case metadata.
# side_number identifies the four wind/vibration cases within each building;
# it does not imply a compass direction. sample_number is local to each case.
tagged_cases = []
case_metadata = cases_info.set_index("case_number", verify_integrity=True)
for building_cases in all_building_data:
    for side_number, (case_number, case) in enumerate(building_cases.items(), start=1):
        metadata = case_metadata.loc[case_number].to_dict()
        tags = {
            "building_label": metadata.pop("building_label"),
            "side_number": side_number,
            "case_number": case_number,
            **metadata,
            "case_name": case["name"],
            "primary_variable": PRIMARY_VARIABLE,
        }
        tagged = case["data"].copy()
        for column, value in reversed(list(tags.items())):
            tagged.insert(0, column, value)
        tagged.insert(len(tags), "sample_number", range(1, len(tagged) + 1))
        tagged_cases.append(tagged)

all_building_df = pd.concat(tagged_cases, ignore_index=True)
del tagged_cases, tagged
##
building_number = 5
building_data = all_building_df[all_building_df["building_label"] == building_number].reset_index(drop=True)
floor_numbers = [1,9,18,27,37]

floor_number = 27
uniform_space = True
# Use the responses available at this floor (displacement is only stored at 37).
pair_variables = [v for v in ("w", "a_rms", "a", "d", "u")
                  if f"{v}_{floor_number}" in building_data.columns]
if not pair_variables or building_data.empty:
    raise ValueError("No data available for the selected building and floor")
side_groups = list(building_data.groupby("side_number", sort=True))
if len(side_groups) != 4:
    raise ValueError("Expected four sides for the selected building")

fig = plt.figure(figsize=(7.2, 6.8), layout="constrained")
fig.get_layout_engine().set(w_pad=0.02, h_pad=0.02, wspace=0.02, hspace=0.02)
panels = fig.subfigures(2, 2).flat
for panel, (side_number, side_data) in zip(panels, side_groups):
    subset = side_data[[f"{v}_{floor_number}" for v in pair_variables]].dropna()
    if subset.empty:
        raise ValueError(f"No complete samples for side {side_number}")
    values = pv.to_pseudo_obs(subset.to_numpy()) if uniform_space else subset.to_numpy()
    correlations = pd.DataFrame(values).corr()
    num_vars = len(pair_variables)
    axes = panel.subplots(num_vars, num_vars, squeeze=False)
    metadata = side_data.iloc[0]
    side_title = str(metadata['wind_case']).replace("Wind (", "").rstrip(")")
    vibration_title = str(metadata['vibration']).replace(" vibrations", "")
    panel.suptitle(f"Side {side_number}: {side_title}, {vibration_title}", fontsize=8)
    for i in range(num_vars):
        for j in range(num_vars):
            ax = axes[i, j]
            if i < j:
                ax.set_visible(False)
                continue
            if i == j:
                ax.hist(values[:, i], bins=15, color="silver", edgecolor="gray")
                if j == 0:
                    ax.set_ylabel("Count", fontsize=7)
            else:
                ax.plot(values[:, j], values[:, i], ".", markersize=2, alpha=0.4,
                        rasterized=True)
                if j == 0:
                    ax.set_ylabel(pair_variables[i], fontsize=7)
                ax.text(0.5, 0.95, f"r={correlations.iloc[i, j]:.2f}",
                        transform=ax.transAxes, ha="center", va="top", fontsize=7,
                        bbox=dict(facecolor="white", edgecolor="none", pad=0.2, alpha=0.8))
            if i == num_vars - 1:
                ax.set_xlabel(pair_variables[j], fontsize=7)
            ax.tick_params(labelsize=7, labelbottom=i == num_vars - 1,
                           labelleft=j == 0, pad=1, length=2)
            ax.spines[["top", "right"]].set_visible(False)
            if uniform_space:
                ax.set_xlim(0, 1)
                ax.set_xticks([0, 1])
                if i != j:
                    ax.set_ylim(0, 1)
                    ax.set_yticks([0, 1])
fig.suptitle(f"Building {building_number} — floor {floor_number}\n"
             f"{'Uniform pseudo-observations' if uniform_space else 'Original values'}", fontsize=9)
#fig.savefig(BNDATA_PATH / f"pair_plot_building_{building_number}_floor_{floor_number}.pdf",
#            dpi=300)
plt.show()


##
resp_colors = ["#d53e4fff", "#f46d43ff", "#66c2a5ff", "#3288bdff"]
main_names = []
main_max_prob = []

# Plot exceedance probabilities after the complete DataFrame is available.
for building_cases in all_building_data:
    name = next(iter(building_cases.values()))["name"]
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

        if variable_to_check == "drift":
            drift = data[[c for c in data.columns if c.startswith('d')]]
            prob_exceedance = (drift > DRIFT_MAX_NTC_CDMX).mean()
        elif variable_to_check == "acc":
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
    plt.title(f"{main_building_name}\n $P({variable_to_check.capitalize()}> {variable_to_check.capitalize()}_{{max}})$")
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
plt.title(f"Max $P({variable_to_check.capitalize()}> {variable_to_check.capitalize()}_{{max}})$")
plt.legend(
    loc="upper left",
    bbox_to_anchor=(1.02, 1),
    frameon=True,
    fontsize=8,
)
plt.tight_layout()
plt.show()
##

