clc, clear

% ----- Modify all the files to add save csv output ----
%-- Get all files
% Define variable options
locations = {'Cancun', 'Huixquilucan'};
with_fvds_options = {true, false};
soil_types = {'Hard rock', 'Soft soil'};
wind_bases = {'44', '22'};
wind_vibrations_options = {'Across', 'Along'};
path = '.../BN_ivan/Analysis cases';

% Initialize a list to store the file paths
file_paths = {};

% Construct all combinations
for loc = locations
    for with_fvds = with_fvds_options
        for soil_type = soil_types
            for wind_base = wind_bases
                for wind_vibration = wind_vibrations_options
                    % Create the file path
     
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
                    
                    % Construct the file_path
                    file_path = sprintf('%s/%s/%s/%s/Wind (B = %s m)/%s-wind vibrations', ...
                        path, place, fvds, soil, wind_base{1}, wind_vibration{1});
                    
                    % Append to the list
                    file_name = 'Structural_vibrations.m';
                    file_pathi = fullfile(file_path, file_name);
                    file_paths{end + 1} = file_pathi;

                end
            end
        end
    end
end


%% MOD FILES TO ADD SAVE CSV ALL FILES
%delete from line 912 onwards of file_paths{i}
for i = 1:length(file_paths)
infile = file_paths{i};        % specify the file to edit
tmpfile = [infile, '.tmp'];    % temporary output file

% Read file lines (R2020b+). Otherwise use fallback for older MATLAB.
if exist('readlines', 'file') == 2
    L = readlines(infile);
else
    fid = fopen(infile, 'r');
    if fid == -1
        error('Could not open input file: %s', infile);
    end
    C = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', '');
    fclose(fid);
    L = string(C{1});
end

% Keep up to line 912
if numel(L) > 912
    L = L(1:912);
end

% Block to append
newBlock = [
    
    "    t = Viento(:,1,kk);                            % Tiempo (s)"
    "    deltat = t(2) - t(1);                         "
    "    Fuerzas = Viento(:,2:(Entrepisos+1),kk);      % Fuerzas por entrepiso (N)"
    ""
    "    f_1 = (Fuerzas./2)'; % nodos viga de flexión"
    "    f_2 = (Fuerzas./2)'; % nodos viga de corte"
    ""
    "    vector1 = zeros(N1, length(t));"
    "    for i = 1:N1"
    "        vector1(i,:) = f_1(i,:) .* z(i);"
    "    end"
    ""
    "    vector2 = zeros(N2, length(t));"
    "    for i = 1:N2"
    "        vector2(i,:) = f_2(i,:) .* z(i);"
    "    end"
    ""
    "    f = zeros(n, length(t)); % Fuerzas eólicas para el sistema acoplado"
    "    for i = 1:length(t)"
    "        f(1,i)    = sum(vector1(:,i));"
    "        f(2,i)    = sum(f_1(:,i));"
    "        f(N1+3,i) = sum(vector2(:,i));"
    "        f(N1+4,i) = sum(f_2(:,i));"
    "    end"
    "    f(3:(N1+2),:) = f_1;"
    "    f((N1+5):n,:) = f_2;"
    ""
    "    % ========================================================="
    "    % STATE-SPACE MODEL"
    "    % ========================================================="
    "    A_sys = [zeros(n) eye(n); -(M\K) -(M\C)];"
    "    B_sys = [zeros(n); M\eye(n)];"
    ""
    "    C_out = [eye(n) zeros(n);"
    "             zeros(n) eye(n);"
    "             -(M\K) -(M\C)];"
    ""
    "    D_out = [zeros(n,n);"
    "             zeros(n,n);"
    "             M\eye(n)];"
    ""
    "    sys = ss(A_sys, B_sys, C_out, D_out);"
    ""
    "    % ========================================================="
    "    % SYSTEM RESPONSE"
    "    % ========================================================="
    "    Y = lsim(sys, f', t);"
    ""
    "    y_disp = Y(:, 1:n);"
    "    y_vel  = Y(:, n+1:2*n);"
    "    y_acc  = Y(:, 2*n+1:3*n);"
    ""
    "    Dr = y_disp(:,1);             % rotación suelo"
    "    Dt = y_disp(:,2);             % traslación suelo"
    "    Drel = y_disp(:,3:(N1+2));    % desplazamientos relativos"
    ""
    "    Vr = y_vel(:,1);"
    "    Vt = y_vel(:,2);"
    "    Vrel = y_vel(:,3:(N1+2));"
    ""
    "    Ar = y_acc(:,1);"
    "    At = y_acc(:,2);"
    "    Arel = y_acc(:,3:(N1+2));"
    ""
    "    DT = zeros(length(t), N1);    % desplazamientos totales"
    "    VT = zeros(length(t), N1);    % velocidades totales"
    "    AT = zeros(length(t), N1);    % aceleraciones totales"
    "    d_r = zeros(length(t), N1);   %#ok<NASGU> % drift relativo"
    "    dtot = zeros(length(t), N1);  % drift total"
    ""
    "    for i = 1:N1"
    "        DT(:,i) = Dt + Dr.*z(i) + Drel(:,i);"
    "        VT(:,i) = Vt + Vr.*z(i) + Vrel(:,i);"
    "        AT(:,i) = At + Ar.*z(i) + Arel(:,i);"
    ""
    "        if i == 1"
    "            d_r(:,i)  = Drel(:,1) / z(1);"
    "            dtot(:,i) = (DT(:,1) - Dt) / z(1);"
    "        else"
    "            d_r(:,i)  = (Drel(:,i) - Drel(:,i-1)) / (z(i) - z(i-1));"
    "            dtot(:,i) = (DT(:,i)   - DT(:,i-1))   / (z(i) - z(i-1));"
    "        end"
    "    end"
    ""
    "    % ========================================================="
    "    % OPTIONAL: STORE ALL SIMULATIONS"
    "    % ========================================================="
    "    Desplazamientos(:,1,kk) = t;"
    "    Desplazamientos(:,2:(N1+1),kk) = DT;"
    ""
    "    Velocidades(:,1,kk) = t;"
    "    Velocidades(:,2:(N1+1),kk) = VT;"
    ""
    "    Aceleraciones(:,1,kk) = t;"
    "    Aceleraciones(:,2:(N1+1),kk) = AT;"
    ""
    "    Drift(:,1,kk) = t;"
    "    Drift(:,2:(N1+1),kk) = dtot;"
    ""
    "    % ========================================================="
    "    % CURRENT SIMULATION ONLY: RMS / MAX MATRICES (2 COLUMNS)"
    "    % col 1 = z, col 2 = result of current simulation"
    "    % ========================================================="
    "    D_rms_sim     = [z(:), zeros(N1,1)];"
    "    D_max_sim     = [z(:), zeros(N1,1)];"
    "    V_rms_sim     = [z(:), zeros(N1,1)];"
    "    V_max_sim     = [z(:), zeros(N1,1)];"
    "    A_rms_sim     = [z(:), zeros(N1,1)];"
    "    A_max_sim     = [z(:), zeros(N1,1)];"
    "    Drift_rms_sim = [z(:), zeros(N1,1)];"
    "    Drift_max_sim = [z(:), zeros(N1,1)];"
    "    F_rms_sim     = [z(:), zeros(N1,1)];"
    "    F_max_sim     = [z(:), zeros(N1,1)];"
    ""
    "    for i = 1:N1"
    "        D_rms_sim(i,2)     = rms(DT(:,i));"
    "        D_max_sim(i,2)     = max(abs(DT(:,i)));"
    ""
    "        V_rms_sim(i,2)     = rms(VT(:,i));"
    "        V_max_sim(i,2)     = max(abs(VT(:,i)));"
    ""
    "        A_rms_sim(i,2)     = rms(AT(:,i));"
    "        A_max_sim(i,2)     = max(abs(AT(:,i)));"
    ""
    "        Drift_rms_sim(i,2) = rms(dtot(:,i));"
    "        Drift_max_sim(i,2) = max(abs(dtot(:,i)));"
    ""
    "        F_rms_sim(i,2)     = rms(Fuerzas(:,i));"
    "        F_max_sim(i,2)     = max(abs(Fuerzas(:,i)));"
    "    end"
    ""
    "    % ========================================================="
    "    % CURRENT SIMULATION ONLY: DATA FOR CONCOMITANTS"
    "    % Each matrix is [time, floor1, floor2, ..., floorN]"
    "    % ========================================================="
    "    data_sim.Desplazamientos = [t, DT];"
    "    data_sim.Velocidades     = [t, VT];"
    "    data_sim.Aceleraciones   = [t, AT];"
    "    data_sim.Drift           = [t, dtot];"
    "    data_sim.Viento          = [t, Fuerzas];"
    ""
    "    dmax_con  = getConcomitants(data_sim, 'Desplazamientos', D_max_sim, 'D_max');"
    "    vmax_con  = getConcomitants(data_sim, 'Velocidades',     V_max_sim, 'V_max');"
    "    amax_con  = getConcomitants(data_sim, 'Aceleraciones',   A_max_sim, 'A_max');"
    "    drmax_con = getConcomitants(data_sim, 'Drift',           Drift_max_sim, 'Drift_max');"
    "    fmax_con  = getConcomitants(data_sim, 'Viento',          F_max_sim, 'F_max');"
    ""
    "    % ========================================================="
    "    % CREATE FOLDERS"
    "    % ========================================================="
    "    no_sim = kk;"
    ""
    "    sim_base_folder = fullfile('sim_results', ['sim_no_', num2str(no_sim)]);"
    "    con_folder = fullfile(sim_base_folder, 'max_concomitant_results');"
    "    max_folder = fullfile(sim_base_folder, 'max_results');"
    ""
    "    if ~exist(con_folder, 'dir')"
    "        mkdir(con_folder);"
    "    end"
    "    if ~exist(max_folder, 'dir')"
    "        mkdir(max_folder);"
    "    end"
    ""
    "    % ========================================================="
    "    % SAVE CONCOMITANT TABLES"
    "    % ========================================================="
    "    writetable(dmax_con,  fullfile(con_folder, 'dmax_con.csv'));"
    "    writetable(vmax_con,  fullfile(con_folder, 'vmax_con.csv'));"
    "    writetable(amax_con,  fullfile(con_folder, 'amax_con.csv'));"
    "    writetable(drmax_con, fullfile(con_folder, 'drmax_con.csv'));"
    "    writetable(fmax_con,  fullfile(con_folder, 'fmax_con.csv'));"
    ""
    "    % ========================================================="
    "    % SAVE MAX / RMS MATRICES (ONLY CURRENT SIMULATION)"
    "    % ========================================================="
    "    saveTwoColumnCSV(fullfile(max_folder, 'D_rms.csv'),     D_rms_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'D_max.csv'),     D_max_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'V_rms.csv'),     V_rms_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'V_max.csv'),     V_max_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'A_rms.csv'),     A_rms_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'A_max.csv'),     A_max_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'Drift_rms.csv'), Drift_rms_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'Drift_max.csv'), Drift_max_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'F_rms.csv'),     F_rms_sim);"
    "    saveTwoColumnCSV(fullfile(max_folder, 'F_max.csv'),     F_max_sim);"
    "end"
    ""
    "tiempo = toc;"
    "disp(['Tiempo de ejecución: ', num2str(tiempo), ' s'])"
    ""
    "function con_table = getConcomitants(data, targetField, targetMax, targetLabel)"
    "% GETCONCOMITANTS"
    "% data.<field>  = [time, response_1, response_2, ..., response_N]"
    "% targetMax     = [measure_point, extreme_value]"
    ""
    "    fields = fieldnames(data);"
    "    otherFields = fields(~strcmp(fields, targetField));"
    ""
    "    nCases = size(targetMax, 1);"
    "    results = nan(nCases, 1 + numel(otherFields));"
    ""
    "    targetMatrix = data.(targetField);"
    ""
    "    for i = 1:nCases"
    "        targetVal = targetMax(i, 2);"
    ""
    "        % response of story i is in column i+1"
    "        [~, idx] = min(abs(targetMatrix(:, i+1) - targetVal));"
    ""
    "        results(i,1) = targetVal;"
    ""
    "        for j = 1:numel(otherFields)"
    "            thisMatrix = data.(otherFields{j});"
    "            results(i,j+1) = thisMatrix(idx, i+1);"
    "        end"
    "    end"
    ""
    "    varNames = [{targetLabel}, otherFields'];"
    "    con_table = array2table(results, 'VariableNames', varNames);"
    "    con_table = addvars(con_table, targetMax(:,1), 'Before', 1, ..."
    "                        'NewVariableNames', 'measure_point');"
    "end"
    ""
    "function saveTwoColumnCSV(filename, M)"
    "% SAVETWOCOLUMNCSV"
    "% Saves a 2-column numeric matrix to csv."
    "    writematrix(M, filename);"
    "end"
];

L = [L; newBlock];

% Write output (R2020b+). Otherwise use fallback for older MATLAB.
if exist('writelines', 'file') == 2
    writelines(L, tmpfile);
else
    fid = fopen(tmpfile, 'w');
    if fid == -1
        error('Could not open output file: %s', tmpfile);
    end
    for k = 1:numel(L)
        fprintf(fid, '%s\n', L(k));
    end
    fclose(fid);
end


% Replace original file with tmp (backup original)
backup = [infile, '.bak'];
movefile(infile, backup, 'f');    % keep backup
movefile(tmpfile, infile, 'f');
disp(['File updated. Backup saved as: ', backup]);
end