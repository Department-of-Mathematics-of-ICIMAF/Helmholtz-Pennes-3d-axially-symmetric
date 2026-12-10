function resumen_result = run_hp3d_cases(case_defs)
%RUN_HP3D_CASES Ejecuta Helmholtz y Pennes para uno o varios casos.
%   Cada caso se calcula desde cero. El estado running/done/failed se
%   guarda en outputs/estado_experimentos.mat y el resumen cientifico de
%   25 columnas en outputs/resumen_result.mat. Un caso fallido se registra
%   y no impide continuar con los restantes.

    if ~iscell(case_defs) || isempty(case_defs)
        error('run_hp3d_cases:InvalidCases', ...
              'CASE_DEFS debe ser un arreglo celda no vacio.');
    end

    % Crear figuras invisibles y restaurar la preferencia original al salir,
    % tanto si la ejecucion termina correctamente como si ocurre un error.
    previous_figure_visibility = get(0, 'DefaultFigureVisible');
    restore_figure_visibility = onCleanup( ...
        @() set(0, 'DefaultFigureVisible', previous_figure_visibility)); %#ok<NASGU>
    set(0, 'DefaultFigureVisible', 'off');

    root_dir = get_project_root();
    helmholtz_dir = fullfile(root_dir, 'Helmholtz', 'Variable k Helmholtz');
    pennes_dir = fullfile(root_dir, 'Pennes', 'Pennes_3_layers');

    resumen_dir = fullfile(root_dir, 'outputs');
    if ~exist(resumen_dir, 'dir')
        mkdir(resumen_dir);
    end
    resumen_file = fullfile(resumen_dir, 'resumen_result.mat');
    status_file = fullfile(resumen_dir, 'estado_experimentos.mat');

    nombres_resumen = { ...
        'R', 'a', 'rl', 'Ndof_Helm', 'Time_Helm', 'Z_max_Helm', 'abs_p_max', ...
        'z_up_Helm', 'abs_p_up', 'z_down_Helm', 'abs_p_down', ...
        'rho_right_Helm', 'z_right_Helm', 'abs_p_right', 'MinMrJ', ...
        't_stop', 'tf', 'Ndof_Pen', 'Time_Pen', 'T_Z_max_Helm', ...
        'Z_max_Pen', 'T_max', 'T_up', 'T_down', 'T_right'};
    resumen_result = load_summary_table(resumen_file, nombres_resumen);

    for case_index = 1:numel(case_defs)
        [params, metadata] = prepare_parameter_set(case_defs{case_index});
        R = params.r;
        a = params.a;
        rl = sqrt(params.zc^2 + a^2);
        params.rl = rl;

        if isfield(params, 'sweep_i') && isfield(params, 'sweep_j')
            case_label = sprintf('i=%d, j=%d', params.sweep_i, params.sweep_j);
        else
            case_label = sprintf('caso %d', case_index);
        end

        fprintf('\n[%d/%d] %s: R=%.12g, a=%.12g, r_L=%.12g\n', ...
                case_index, numel(case_defs), case_label, R, a, rl);
        update_case_status(status_file, R, a, rl, 'running');

        try
            output_dir = create_run_output_dir( ...
                fullfile(helmholtz_dir, 'outputs'), params, metadata, ...
                case_index, 'variable');
            write_parameter_summary(output_dir, params, metadata, 'variable');

            [last_max, preim, XYQ, quarter_points, Ndof_Helm, Time_Helm, MinMrJ] = ...
                run_helmholtz_stage(params, output_dir, helmholtz_dir, root_dir);

            params.quarter_points = quarter_points;
            horizontal_semi_axis = abs(quarter_points(1,1));
            vertical_semi_axis = mean(abs(quarter_points(2:3,2)-last_max(1)));
            params.quarter_semi_axes = ...
                [horizontal_semi_axis, vertical_semi_axis];
            write_parameter_summary(output_dir, params, metadata, 'variable');

            helmholtz_file = fullfile(output_dir, 'helmholtz_results.mat');
            save(helmholtz_file, 'last_max', 'preim', 'XYQ', ...
                 'quarter_points', 'params', 'Ndof_Helm', 'Time_Helm', 'MinMrJ');

            outdir_pennes = create_pennes_output_dir(pennes_dir, a, rl);
            pennes_results = run_pennes_stage( ...
                R, a, rl, helmholtz_file, outdir_pennes, quarter_points, ...
                last_max, pennes_dir, root_dir, params);

            pennes_meta = struct();
            pennes_meta.case_name = 'Pennes_3_layers';
            pennes_meta.helmholtz_outdir = output_dir;
            pennes_meta.helmholtz_metadata = metadata;
            pennes_meta.helmholtz_params = params;
            pennes_meta.pennes_filenameQ = helmholtz_file;
            save(fullfile(outdir_pennes, 'pennes_meta.mat'), 'pennes_meta');

            fila_resumen = make_summary_row( ...
                R, a, rl, last_max, quarter_points, Ndof_Helm, Time_Helm, ...
                MinMrJ, pennes_results);
            resumen_result = upsert_keyed_row(resumen_result, fila_resumen);
            save(resumen_file, 'resumen_result');

            update_case_status(status_file, R, a, rl, 'done');
            fprintf('Caso finalizado. Resumen: %s\n', resumen_file);
        catch exception
            update_case_status(status_file, R, a, rl, 'failed');
            close(findall(0, 'Type', 'figure'));
            fprintf(2, 'Caso fallido (%s): %s\n', case_label, exception.message);
            fprintf(2, 'Se registrara como failed y se continuara con el siguiente.\n');
        end
    end
end

function [last_max, preim, XYQ, quarter_points, Ndof_Helm, Time_Helm, MinMrJ] = ...
    run_helmholtz_stage(params, output_dir, helmholtz_dir, root_dir)
% Ejecuta Helmholtz con un path aislado del resto de las etapas.
    original_path = path;
    restore_path = onCleanup(@() path(original_path)); %#ok<NASGU>
    addpath(fullfile(root_dir, 'utils'));
    addpath(helmholtz_dir);
    clear mainHelmholtzMultipatch_3Daxial ...
          radiationmatricesHelmholtz_3Daxial ParametMultipatch_mediodominio ...
          ultimo_maximo_local preimagen_linea_focal quarter_pressure_points;

    [last_max, preim, XYQ, quarter_points, Ndof_Helm, Time_Helm, MinMrJ] = ...
        mainHelmholtzMultipatch_3Daxial(params, output_dir);
end

function pennes_results = run_pennes_stage( ...
    R, a, rl, helmholtz_file, outdir_pennes, quarter_points, last_max, ...
    pennes_dir, root_dir, params)
% Ejecuta Pennes sin modificar sus archivos ni conservar su path despues.
    tf = 60;
    tstop = 30;
    if isfield(params, 'tf') && ~isempty(params.tf)
        tf = params.tf;
    end
    if isfield(params, 'tstop') && ~isempty(params.tstop)
        tstop = params.tstop;
    end
    original_path = path;
    restore_path = onCleanup(@() path(original_path)); %#ok<NASGU>
    addpath(fullfile(root_dir, 'utils'));
    addpath(pennes_dir);
    addpath(fullfile(pennes_dir, 'utils'));
    clear mainPennesODE ultimo_maximo_local eval_T_en_rhoz;

    pennes_results = mainPennesODE( ...
        R, a, rl, helmholtz_file, tf, tstop, outdir_pennes, 0, 3*pi/2, ...
        quarter_points, last_max);
end

function output_dir = create_pennes_output_dir(pennes_dir, a, rl)
% Conserva la convencion de salida existente de Pennes.
    outputs_root = fullfile(pennes_dir, 'outputs');
    if ~exist(outputs_root, 'dir')
        mkdir(outputs_root);
    end
    base_folder_name = sprintf('%g_per_layers_%g', a, rl);
    output_dir = fullfile(outputs_root, base_folder_name);
    if exist(output_dir, 'dir')
        suffix = 1;
        while true
            candidate = fullfile(outputs_root, ...
                                 sprintf('%s_%02d', base_folder_name, suffix));
            if ~exist(candidate, 'dir')
                output_dir = candidate;
                break
            end
            suffix = suffix + 1;
        end
    end
end

function resumen_result = load_summary_table(resumen_file, nombres_resumen)
% Carga el resumen y remapea sus columnas por encabezado.
%   Una tabla de 24 columnas se migra a 25 sin perder datos; MinMrJ queda
%   como NaN en las corridas anteriores, donde todavia no se almacenaba.
    ncols = numel(nombres_resumen);
    resumen_result = cell(1, ncols);
    resumen_result(1,:) = nombres_resumen;
    if exist(resumen_file, 'file') ~= 2
        return
    end

    S = load(resumen_file);
    if ~isfield(S, 'resumen_result') || ~iscell(S.resumen_result) ...
            || isempty(S.resumen_result)
        return
    end
    old_table = S.resumen_result;
    old_headers = old_table(1,:);
    nrows = size(old_table, 1);
    resumen_result = cell(nrows, ncols);
    resumen_result(1,:) = nombres_resumen;
    if nrows >= 2
        resumen_result(2:end,:) = repmat({NaN}, nrows-1, ncols);
    end

    for col = 1:ncols
        old_col = find(strcmp(old_headers, nombres_resumen{col}), 1, 'first');
        if ~isempty(old_col)
            resumen_result(2:end,col) = old_table(2:end,old_col);
        end
    end
end

function fila = make_summary_row( ...
    R, a, rl, last_max, quarter_points, Ndof_Helm, Time_Helm, MinMrJ, pennes_results)
% Construye una fila con el mismo orden de 25 columnas ya existente.
    Z_max_Helm = last_max(1);
    abs_p_max = last_max(2);
    z_up_Helm = quarter_points(2,2);
    abs_p_up = quarter_points(2,3);
    z_down_Helm = quarter_points(3,2);
    abs_p_down = quarter_points(3,3);
    rho_right_Helm = quarter_points(1,1);
    z_right_Helm = quarter_points(1,2);
    abs_p_right = quarter_points(1,3);

    t_stop = pennes_results.tstop;
    tf = pennes_results.tf;
    Ndof_Pen = pennes_results.Ndof;
    Time_Pen = pennes_results.solver_time;
    uml = pennes_results.ultimo_max_local;
    T_Z_max_Helm = uml.T_en_last_max_helmholtz;
    Z_max_Pen = uml.Z_max_local;
    T_max = uml.T_max_local;
    Tq = pennes_results.T_quarter_helmholtz.T;
    T_right = Tq(1);
    T_up = Tq(2);
    T_down = Tq(3);

    fila = {R, a, rl, Ndof_Helm, Time_Helm, Z_max_Helm, abs_p_max, ...
            z_up_Helm, abs_p_up, z_down_Helm, abs_p_down, ...
            rho_right_Helm, z_right_Helm, abs_p_right, MinMrJ, ...
            t_stop, tf, Ndof_Pen, Time_Pen, T_Z_max_Helm, ...
            Z_max_Pen, T_max, T_up, T_down, T_right};
end

function table_data = upsert_keyed_row(table_data, row_data)
% Inserta o actualiza una fila identificada por R, a y rl.
    row_idx = find_keyed_row(table_data, row_data(1:3));
    if isempty(row_idx)
        row_idx = size(table_data, 1) + 1;
    end
    table_data(row_idx,1:numel(row_data)) = row_data;
end

function update_case_status(status_file, R, a, rl, status)
% Actualiza y guarda inmediatamente el estado de un experimento.
    headers = {'R', 'a', 'rl', 'status'};
    if exist(status_file, 'file') == 2
        S = load(status_file);
        if isfield(S, 'estado_experimentos') ...
                && iscell(S.estado_experimentos) ...
                && size(S.estado_experimentos, 2) == numel(headers)
            estado_experimentos = S.estado_experimentos;
        else
            estado_experimentos = cell(1, numel(headers));
        end
    else
        estado_experimentos = cell(1, numel(headers));
    end
    estado_experimentos(1,:) = headers;
    row_idx = find_keyed_row(estado_experimentos, {R, a, rl});
    if isempty(row_idx)
        row_idx = size(estado_experimentos, 1) + 1;
    end
    estado_experimentos(row_idx,:) = {R, a, rl, status};
    save(status_file, 'estado_experimentos');
end

function row_idx = find_keyed_row(table_data, key)
% Busca R, a y rl con la tolerancia usada por el resumen original.
    row_idx = [];
    if size(table_data, 1) < 2
        return
    end
    try
        K = cell2mat(table_data(2:end,1:3));
    catch
        return
    end
    values = cell2mat(key);
    tol_key = 1e-9;
    match = find( ...
        abs(K(:,1)-values(1)) <= tol_key*max(1,abs(values(1))) & ...
        abs(K(:,2)-values(2)) <= tol_key*max(1,abs(values(2))) & ...
        abs(K(:,3)-values(3)) <= tol_key*max(1,abs(values(3))), 1, 'first');
    if ~isempty(match)
        row_idx = match + 1;
    end
end
