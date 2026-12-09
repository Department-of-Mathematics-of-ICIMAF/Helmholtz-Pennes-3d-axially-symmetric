
%RUN_HELMHOLTZ_K_CONSTANT Ejecuta en secuencia los casos con k constante.
%   RESULTS = RUN_HELMHOLTZ_K_CONSTANT() lee inputs/helmholtz_k_constant.json.
%   RESULTS = RUN_HELMHOLTZ_K_CONSTANT(INPUT_FILE) usa otro fichero JSON.
%
%   Cada elemento de RESULTS contiene last_max, preim, XYQ, params,
%   metadata y output_dir. Las corridas no se ejecutan en paralelo.
input_file = 'inputs/helmholtz_k_constant.json';
root_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root_dir, 'utils'));
results = run_helmholtz_cases('constant', input_file);

% results{i}
%  struct with fields:
% 
%      last_max: [0.1262 1.6944e-10]
%          preim: [1×3 struct]
%            XYQ: [187500×3 double]
%         params: [1×1 struct]
%       metadata: [1×1 struct]
%     output_dir: '/home/flach7/Documentos/Icimaf/Github/Helmholtz-3d-axially-symmetric/Helmholtz/Variable k Helmholtz/outputs/001_capas_base_n10'
