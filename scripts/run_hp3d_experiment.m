function run_hp3d_experiment(base_file)
%RUN_HP3D_EXPERIMENT Ejecuta las 100 combinaciones del experimento H-P 3D.
%   El experimento barre curvatura (no radio) y semiapertura:
%       1/r_L(i) = 46, 42, ..., 10 m^(-1)
%       a(j) = linspace(0.01, 0.02, 10) m
%   Se usa i como bucle exterior y j como interior. Por tanto, el orden es
%   por filas de (r_L,a): (1,1),...,(1,10), (2,1),...,(10,10).
%
%   Al finalizar intenta construir las nueve matrices 10x10. Los casos
%   fallidos quedan como NaN y se pueden completar volviendo a ejecutar
%   el barrido, pues las claves (R,a,rl) del resumen se actualizan.

    root_dir = fileparts(fileparts(mfilename('fullpath')));

    % Configuracion local opcional, por ejemplo rutas de GeoPDEs/NURBS.
    % Este archivo no se versiona; si no existe, la ejecucion continua.
    local_paths_file = fullfile(root_dir, 'local_paths.m');
    if isfile(local_paths_file)
        run(local_paths_file);
    end

    addpath(fullfile(root_dir, 'utils'));
    if nargin < 1 || isempty(base_file)
        base_file = fullfile(root_dir, 'inputs', 'hp3d_base.json');
    end

    cases = generate_hp3d_cases(base_file);
    run_hp3d_cases(cases);
    build_hp3d_matrices();
end
