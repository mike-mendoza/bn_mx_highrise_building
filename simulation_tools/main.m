clc; clear


% Define variable options
locations = {'Cancun', 'Huixquilucan'};
with_fvds_options = {true, false};
soil_types = {'Hard rock', 'Soft soil'};
wind_bases = {'44', '22'};
wind_vibrations_options = {'Across', 'Along'};
root_path = '/Users/miguel_mendozalugo/Library/CloudStorage/OneDrive-Personal/mac_windows_share_folder/BN_ivan/Analysis cases';

% Initialize lists
file_paths = {};
run_one_sim_paths = {};

% Construct all combinations
for loc = locations
    for with_fvds = with_fvds_options
        for soil_type = soil_types
            for wind_base = wind_bases
                for wind_vibration = wind_vibrations_options

                    % Determine the place
                    if strcmp(loc{1}, 'Cancun')
                        place = sprintf('%s (hurricane cat 3)', loc{1});
                    else
                        place = sprintf('%s (extra tropical wind)', loc{1});
                    end

                    % Determine FVDs
                    if with_fvds{1}
                        fvds = 'With FVDs';
                    else
                        fvds = 'Without FVDs';
                    end

                    soil = soil_type{1};

                    % Construct folder path
                    folder_path = sprintf('%s/%s/%s/%s/Wind (B = %s m)/%s-wind vibrations', ...
                        root_path, place, fvds, soil, wind_base{1}, wind_vibration{1});


                    % Generated function path
                    run_one_sim_file = fullfile(folder_path, 'run_one_sim.m');
                    run_one_sim_paths{end + 1} = run_one_sim_file;

                end
            end
        end
    end
end

%%
list_case_indices


%% Run one generated case
i = 1; %case number to run

run_one_sim_file = run_one_sim_paths{i};
case_folder = fileparts(run_one_sim_file);

fprintf('Running generated function from folder: %s\n', case_folder);


old_folder = pwd;
cleanupObj = onCleanup(@() cd(old_folder));

cd(case_folder);

% Call the generated function
% First argument: simulation number / seed / folder subfix
% Second argument: output folder
run_one_sim(1, 'sim_results');

%% for run n simulations one case
i = 7; %case number to run
old_folder = pwd;
case_folder = fileparts(run_one_sim_paths{i});
cd(case_folder);

%kk simulation number / seed / folder subfix
for kk = 1:3
    run_one_sim(kk, 'sim_results');
end

cd(old_folder);