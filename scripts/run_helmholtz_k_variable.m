
%RUN_HELMHOLTZ_K_VARIABLE Ejecuta en secuencia los casos con k variable.
%   RESULTS = RUN_HELMHOLTZ_K_VARIABLE() lee inputs/helmholtz_k_variable.json.
%   RESULTS = RUN_HELMHOLTZ_K_VARIABLE(INPUT_FILE) usa otro fichero JSON.
%
%   Cada elemento de RESULTS contiene last_max, preim, XYQ, params,
%   metadata y output_dir. Las corridas no se ejecutan en paralelo.

% ---------------------------------------------------------------------
% ETAPA 1: Helmholtz
% ---------------------------------------------------------------------
input_file = 'inputs/helmholtz_k_variable.json';
root_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root_dir, 'utils'));
addpath(fullfile(root_dir, 'inputs'));
results = run_helmholtz_cases('variable', input_file);

% ---------------------------------------------------------------------
% ETAPA 2: Pennes
% ---------------------------------------------------------------------
n = numel(results);
fprintf('\n=== ETAPA 2: Pennes ===\n');
P = cell(n,1);

case_name = 'Pennes_3_layers';
% Raiz de salida: <pennes_dir>/outputs
pennes_outputs_root = fullfile(root_dir, 'Pennes', case_name, 'outputs');
if ~exist(pennes_outputs_root, 'dir')
    mkdir(pennes_outputs_root);
end

addpath(fullfile(root_dir, 'Pennes', case_name));
addpath(fullfile(root_dir, 'Pennes', case_name, 'utils'));

% ---------------------------------------------------------------------
% resumen_result.mat : tabla resumen de todo lo recogido en el programa
%   Primera fila: nombre de todos los parametros.
%   Una fila por ciclo del for (caso), identificada por (R, a, rl):
%   se busca la fila correspondiente y se actualizan sus valores.
% ---------------------------------------------------------------------
nombres_resumen = { ...
    'R', 'a', 'rl', 'Ndof_Helm', 'Time_Helm', 'Z_max_Helm', 'abs_p_max', ...
    'z_up_Helm', 'abs_p_up', 'z_down_Helm', 'abs_p_down', ...
    'rho_right_Helm', 'z_right_Helm', 'abs_p_right', ...
    't_stop', 'tf', 'Ndof_Pen', 'Time_Pen', 'T_Z_max_Helm', ...
    'Z_max_Pen', 'T_max', 'T_up', 'T_down', 'T_right'};
ncols_resumen = numel(nombres_resumen);
% Guardar dentro de <carpeta principal>/outputs/resumen_result.mat
resumen_dir = fullfile(root_dir, 'outputs');
if ~exist(resumen_dir, 'dir')
    mkdir(resumen_dir);
end
resumen_file = fullfile(resumen_dir, 'resumen_result.mat');

if exist(resumen_file, 'file') == 2
    Sres = load(resumen_file);
    if isfield(Sres, 'resumen_result') && iscell(Sres.resumen_result) ...
            && size(Sres.resumen_result, 2) == ncols_resumen
        resumen_result = Sres.resumen_result;
    else
        resumen_result = cell(1, ncols_resumen);
    end
else
    resumen_result = cell(1, ncols_resumen);
end
resumen_result(1, :) = nombres_resumen;   % primera fila: nombres

for i = 1:n
    fmat = fullfile(results{i}.output_dir, 'helmholtz_results.mat');
    if exist(fmat, 'file') ~= 2
        error('No existe: %s', fmat);
    end

    S = load(fmat);
    p = S.params;
    R  = p.r;
    a  = p.a;
    if ~isfield(p,'rl')
        % Intentar z_c con los nombres habituales
        if ~isempty(p.zc)
            zc = p.zc;
            rl = sqrt(zc^2 + a^2);
            fprintf('  [rl] calculado desde z_c=%.6g -> rl=%.6g\n', zc, rl);
        else
            error('  [rl] no encontrado (ni rl ni z_c)');
        end
    else
        rl = p.rl;
    end
    
    % ---- Construccion del nombre de carpeta unico ----
    base_folder_name = sprintf('%g_per_layers_%g', a, rl);
    outdir_pennes = fullfile(pennes_outputs_root, base_folder_name);
    
    if exist(outdir_pennes, 'dir')
        % Buscar el primer sufijo _01, _02, ... disponible
        idx = 1;
        while true
            candidate = fullfile(pennes_outputs_root, ...
                                 sprintf('%s_%02d', base_folder_name, idx));
            if ~exist(candidate, 'dir')
                outdir_pennes = candidate;
                break;
            end
            idx = idx + 1;
        end
    end
    % mainPennesODE crea la carpeta si no existe
    % (aqui aun no existe, pero la pasamos como outdir)
    
    
    fprintf('\n[%d/%d] Pennes: %s\n', i, n, outdir_pennes);
    fprintf('  R=%.6g  a=%.6g  rl=%.6g\n', ...
            R, a, rl);

    % ---- LLAMADA A PENNES (nueva firma de 9 argumentos) ----
    pennes_results = mainPennesODE(R, a, rl, fmat, ...
                                   48, 30, ...
                                   outdir_pennes, ...
                                   0, ...
                                   3*pi/2,...
                                   p.quarter_points, ...
                                   S.last_max);

    % Metadatos del lado Helmholtz para trazabilidad
    pennes_meta = struct();
    pennes_meta.case_name          = case_name;
    pennes_meta.helmholtz_outdir   = results{i}.output_dir;
    pennes_meta.helmholtz_metadata = results{i}.metadata;
    pennes_meta.helmholtz_params   = p;
    pennes_meta.pennes_filenameQ   = fmat;
    save(fullfile(outdir_pennes,'pennes_meta.mat'), 'pennes_meta');

    P{i} = struct('pennes_results',   pennes_results, ...
                  'outdir',           outdir_pennes, ...
                  'case_name',        case_name, ...
                  'helmholtz_outdir', results{i}.output_dir);

    % -----------------------------------------------------------------
    % Actualizar resumen_result.mat: buscar la fila de este ciclo y
    % actualizar sus valores (columnas definidas por NOMBRES_RESUMEN).
    % -----------------------------------------------------------------

    % ---- Valores Helmholtz ----
    if isfield(S, 'Ndof_Helm') && ~isempty(S.Ndof_Helm)
        Ndof_Helm = S.Ndof_Helm;
    else
        Ndof_Helm = NaN;
    end
    if isfield(S, 'Time_Helm') && ~isempty(S.Time_Helm)
        Time_Helm = S.Time_Helm;
    else
        Time_Helm = NaN;
    end

    if ~isempty(S.last_max) && numel(S.last_max) >= 2
        Z_max_Helm = S.last_max(1);   % z donde se alcanza max |p|
        abs_p_max  = S.last_max(2);   % valor de |p| maximo
    else
        Z_max_Helm = NaN;
        abs_p_max  = NaN;
    end

    % quarter_points: filas [horizontal(derecha); superior; inferior],
    % columnas [rho, z, |u|, parche, xi, eta].
    if isfield(p, 'quarter_points') && ~isempty(p.quarter_points)
        qp = p.quarter_points;
    elseif isfield(S, 'quarter_points') && ~isempty(S.quarter_points)
        qp = S.quarter_points;
    else
        qp = [];
    end
    if ~isempty(qp) && size(qp,1) >= 3 && size(qp,2) >= 3
        z_up_Helm   = qp(2,2);   % Z del punto superior
        abs_p_up    = qp(2,3);   % |p| en el punto superior
        z_down_Helm = qp(3,2);   % Z del punto inferior
        abs_p_down  = qp(3,3);   % |p| en el punto inferior
        rho_right_Helm = qp(1,1);   % rho del punto derecho del maximo
        z_right_Helm   = qp(1,2);   % Z del punto derecho del maximo
        abs_p_right    = qp(1,3);   % |p| en el punto derecho
    else
        z_up_Helm = NaN; abs_p_up = NaN;
        z_down_Helm = NaN; abs_p_down = NaN;
        rho_right_Helm = NaN; z_right_Helm = NaN; abs_p_right = NaN;
    end

    % ---- Valores Pennes ----
    t_stop  = pennes_results.tstop;   % tiempo de parada para Pennes
    tf      = pennes_results.tf;      % tiempo final para Pennes
    if isfield(pennes_results, 'Ndof') && ~isempty(pennes_results.Ndof)
        Ndof_Pen = pennes_results.Ndof;   % grados de libertad en Pennes
    else
        Ndof_Pen = NaN;
    end
    if isfield(pennes_results, 'solver_time') && ~isempty(pennes_results.solver_time)
        Time_Pen = pennes_results.solver_time;   % tiempo del solver Pennes
    else
        Time_Pen = NaN;
    end

    uml = pennes_results.ultimo_max_local;
    % Temperatura en el punto de maxima presion (Z_max_Helm)
    if isfield(uml, 'T_en_last_max_helmholtz') && ~isempty(uml.T_en_last_max_helmholtz)
        T_Z_max_Helm = uml.T_en_last_max_helmholtz;
    else
        T_Z_max_Helm = NaN;
    end
    if isfield(uml, 'Z_max_local') && ~isempty(uml.Z_max_local)
        Z_max_Pen = uml.Z_max_local;   % Z del punto de maximo de T
    else
        Z_max_Pen = NaN;
    end
    if isfield(uml, 'T_max_local') && ~isempty(uml.T_max_local)
        T_max = uml.T_max_local;       % valor de temperatura maxima
    else
        T_max = NaN;
    end

    % Temperaturas en los puntos superior/inferior/derecho
    % (T_quarter_helmholtz sigue el orden de quarter_points:
    %  fila1 derecha, fila2 superior, fila3 inferior; t = tstop).
    T_up = NaN; T_down = NaN; T_right = NaN;
    if isfield(pennes_results, 'T_quarter_helmholtz') ...
            && ~isempty(pennes_results.T_quarter_helmholtz) ...
            && isfield(pennes_results.T_quarter_helmholtz, 'T') ...
            && numel(pennes_results.T_quarter_helmholtz.T) >= 3
        Tq = pennes_results.T_quarter_helmholtz.T;
        T_right = Tq(1);   % punto derecho del maximo
        T_up    = Tq(2);   % punto superior
        T_down  = Tq(3);   % punto inferior
    end

    fila_resumen = { R, a, rl, Ndof_Helm, Time_Helm, Z_max_Helm, abs_p_max, ...
                     z_up_Helm, abs_p_up, z_down_Helm, abs_p_down, ...
                     rho_right_Helm, z_right_Helm, abs_p_right, ...
                     t_stop, tf, Ndof_Pen, Time_Pen, T_Z_max_Helm, ...
                     Z_max_Pen, T_max, T_up, T_down, T_right };

    % Buscar la fila correspondiente a este ciclo (clave R, a, rl)
    row_idx = [];
    nrow = size(resumen_result, 1);
    if nrow >= 2
        try
            K = cell2mat(resumen_result(2:nrow, 1:3));
        catch
            K = nan(nrow-1, 3);
        end
        tol_key = 1e-9;
        m = find(abs(K(:,1)-R) <= tol_key*max(1,abs(R)) & ...
                 abs(K(:,2)-a) <= tol_key*max(1,abs(a)) & ...
                 abs(K(:,3)-rl) <= tol_key*max(1,abs(rl)), 1, 'first');
        if ~isempty(m)
            row_idx = m + 1;   % +1 por la fila de nombres
        end
    end
    if isempty(row_idx)
        row_idx = size(resumen_result, 1) + 1;
    end

    resumen_result(row_idx, 1:ncols_resumen) = fila_resumen;

    % Guardar tras cada ciclo
    save(resumen_file, 'resumen_result');
    fprintf('resumen_result.mat actualizado (fila %d).\n', row_idx);
end


fprintf('\nIntegracion Helmholtz -> Pennes finalizada (%d casos).\n', n);
fprintf('Resultados en: %s\n', pennes_outputs_root);
fprintf('Resumen en: %s\n', resumen_file);