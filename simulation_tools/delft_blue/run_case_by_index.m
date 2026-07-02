function run_case_by_index(case_index, kk, cases_root_path, global_output_root)
% RUN_CASE_BY_INDEX
% Select one case folder from the full list and run run_one_sim(kk,...)
% saving results under a global output root while preserving the case
% folder structure.
%
% Example:
%   run_case_by_index(3, 17, '/path/to/cases', '/path/to/output_folder')

    if nargin < 1 || isempty(case_index)
        case_index = 1;
    end
    if nargin < 2 || isempty(kk)
        kk = 1;
    end
    if nargin < 3 || isempty(cases_root_path)
        cases_root_path = '.../BN_ivan/Analysis cases';
    end
    if nargin < 4 || isempty(global_output_root)
        global_output_root = fullfile(cases_root_path, 'sim_results_all_cases');
    end

    locations = {'Cancun', 'Huixquilucan'};
    with_fvds_options = {true, false};
    soil_types = {'Hard rock', 'Soft soil'};
    wind_bases = {'44', '22'};
    wind_vibrations_options = {'Across', 'Along'};

    case_folders = {};

    for loc = locations
        for with_fvds = with_fvds_options
            for soil_type = soil_types
                for wind_base = wind_bases
                    for wind_vibration = wind_vibrations_options

                        if strcmp(loc{1}, 'Cancun')
                            place = sprintf('%s (hurricane cat 3)', loc{1});
                        else
                            place = sprintf('%s (extra tropical wind)', loc{1});
                        end

                        if with_fvds{1}
                            fvds = 'With FVDs';
                        else
                            fvds = 'Without FVDs';
                        end

                        soil = soil_type{1};

                        folder_path = fullfile( ...
                            cases_root_path, ...
                            place, ...
                            fvds, ...
                            soil, ...
                            sprintf('Wind (B = %s m)', wind_base{1}), ...
                            sprintf('%s-wind vibrations', wind_vibration{1}) );

                        case_folders{end+1} = folder_path; %#ok<AGROW>
                    end
                end
            end
        end
    end

    if case_index < 1 || case_index > numel(case_folders)
        error('case_index %d is out of range. Valid range is 1 to %d.', ...
            case_index, numel(case_folders));
    end

    case_folder = case_folders{case_index};
    run_one_sim_file = fullfile(case_folder, 'run_one_sim.m');

    if ~isfile(run_one_sim_file)
        error('run_one_sim.m not found in case folder: %s', case_folder);
    end

    % Build mirrored output path under the global output root
    rel_case_path = erase(case_folder, [cases_root_path filesep]);
    if strcmp(rel_case_path, case_folder)
        error('Case folder is not inside cases_root_path. Check paths.');
    end

    out_root_full = fullfile(global_output_root, rel_case_path);

    if ~exist(out_root_full, 'dir')
        mkdir(out_root_full);
    end

    fprintf('Case index        : %d\n', case_index);
    fprintf('Simulation kk     : %d\n', kk);
    fprintf('Case folder       : %s\n', case_folder);
    fprintf('Global output root: %s\n', global_output_root);
    fprintf('Case output path  : %s\n', out_root_full);

    old_folder = pwd;
    cleanupObj = onCleanup(@() cd(old_folder)); %#ok<NASGU>
    cd(case_folder);

    run_one_sim(kk, out_root_full);
end