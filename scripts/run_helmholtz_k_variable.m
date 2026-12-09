function resumen_result = run_helmholtz_k_variable(input_file)
%RUN_HELMHOLTZ_K_VARIABLE Ejecuta Helmholtz y Pennes desde un archivo JSON.
%   Sin argumentos usa inputs/helmholtz_k_variable.json. Acepta un JSON
%   con un solo juego de parametros o con varios; todos se ejecutan desde
%   cero mediante el mismo orquestador comun del experimento H-P 3D.
%
%   El estado running/done/failed se guarda por separado en
%   outputs/estado_experimentos.mat. La tabla cientifica de 24 columnas se
%   conserva en outputs/resumen_result.mat.

    root_dir = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root_dir, 'utils'));
    if nargin < 1 || isempty(input_file)
        input_file = fullfile(root_dir, 'inputs', 'helmholtz_k_variable.json');
    end

    case_defs = load_parameter_sets(input_file);
    resumen_result = run_hp3d_cases(case_defs);
end
