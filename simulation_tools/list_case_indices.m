function list_case_indices(root_path)
    if nargin < 1 || isempty(root_path)
        root_path = '.../BN_ivan/Analysis cases';
    end

    locations = {'Cancun', 'Huixquilucan'};
    with_fvds_options = {true, false};
    soil_types = {'Hard rock', 'Soft soil'};
    wind_bases = {'44', '22'};
    wind_vibrations_options = {'Across', 'Along'};

    idx = 0;
    for loc = locations
        for with_fvds = with_fvds_options
            for soil_type = soil_types
                for wind_base = wind_bases
                    for wind_vibration = wind_vibrations_options
                        idx = idx + 1;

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

                        folder_path = sprintf('%s/%s/%s/%s/Wind (B = %s m)/%s-wind vibrations', ...
                            root_path, place, fvds, soil, wind_base{1}, wind_vibration{1});

                        fprintf('%2d -> %s\n', idx, folder_path);
                    end
                end
            end
        end
    end
end