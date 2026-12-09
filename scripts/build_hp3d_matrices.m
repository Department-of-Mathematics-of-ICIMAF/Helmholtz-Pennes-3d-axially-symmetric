function matrices = build_hp3d_matrices(summary_file, output_file)
%BUILD_HP3D_MATRICES Construye las nueve matrices 10x10 del experimento.
%   Lee exclusivamente outputs/resumen_result.mat. Las filas corresponden
%   a i (r_L creciente) y las columnas a j (a creciente). Los casos que no
%   tengan una fila completa en el resumen se dejan como NaN.

    root_dir = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root_dir, 'utils'));
    if nargin < 1 || isempty(summary_file)
        summary_file = fullfile(root_dir, 'outputs', 'resumen_result.mat');
    end
    if nargin < 2 || isempty(output_file)
        output_file = fullfile(root_dir, 'outputs', 'hp3d_matrices.mat');
    end

    S = load(summary_file, 'resumen_result');
    table_data = S.resumen_result;
    headers = table_data(1,:);
    column = @(name) find(strcmp(headers, name), 1, 'first');
    required_columns = {'R', 'a', 'rl', 'Z_max_Helm', 'abs_p_max', ...
        'z_up_Helm', 'z_down_Helm', 'rho_right_Helm', 'T_Z_max_Helm', ...
        'T_up', 'T_down', 'T_right'};
    for k = 1:numel(required_columns)
        if isempty(column(required_columns{k}))
            error('build_hp3d_matrices:MissingColumn', ...
                  'Falta la columna %s en el resumen.', required_columns{k});
        end
    end

    curvature_values = 46:-4:10;
    rL_values = 1 ./ curvature_values;
    a_values = linspace(0.01, 0.02, 10);
    result_names = {'p_m', 'z_F', 'z_u', 'z_d', 'r_e', ...
                    't_m', 't_u', 't_d', 't_e'};
    result_columns = {'abs_p_max', 'Z_max_Helm', 'z_up_Helm', ...
        'z_down_Helm', 'rho_right_Helm', 'T_Z_max_Helm', ...
        'T_up', 'T_down', 'T_right'};
    for k = 1:numel(result_names)
        matrices.(result_names{k}) = NaN(10,10);
    end

    missing_cases = zeros(100,2);
    missing_count = 0;
    for i = 1:numel(rL_values)
        for j = 1:numel(a_values)
            row_idx = find_summary_row(table_data, rL_values(i), a_values(j));
            if isempty(row_idx)
                missing_count = missing_count + 1;
                missing_cases(missing_count,:) = [i,j];
                continue
            end
            case_complete = true;
            for k = 1:numel(result_names)
                value = table_data{row_idx, column(result_columns{k})};
                if isnumeric(value) && isscalar(value) && isfinite(value)
                    matrices.(result_names{k})(i,j) = value;
                else
                    case_complete = false;
                end
            end
            if ~case_complete
                missing_count = missing_count + 1;
                missing_cases(missing_count,:) = [i,j];
            end
        end
    end
    missing_cases = missing_cases(1:missing_count,:);

    matrices.rL_values = rL_values;
    matrices.a_values = a_values;
    matrices.missing_cases = missing_cases;
    matrices.summary_file = summary_file;

    output_parent = fileparts(output_file);
    if ~exist(output_parent, 'dir')
        mkdir(output_parent);
    end
    save(output_file, '-struct', 'matrices');

    if ~isempty(missing_cases)
        warning('build_hp3d_matrices:MissingCases', ...
                ['Faltan %d casos o contienen valores no finitos. ' ...
                 'Sus posiciones se dejaron como NaN.'], missing_count);
        disp('Indices [i,j] ausentes:');
        disp(missing_cases);
    end
    fprintf('Matrices del experimento guardadas en: %s\n', output_file);
end

function row_idx = find_summary_row(table_data, rl, a)
% Busca una combinacion sin depender del orden fisico de las filas.
    row_idx = [];
    if size(table_data, 1) < 2
        return
    end
    values = cell2mat(table_data(2:end,1:3));
    tol_key = 1e-9;
    match = find( ...
        abs(values(:,2)-a) <= tol_key*max(1,abs(a)) & ...
        abs(values(:,3)-rl) <= tol_key*max(1,abs(rl)), 1, 'first');
    if ~isempty(match)
        row_idx = match + 1;
    end
end
