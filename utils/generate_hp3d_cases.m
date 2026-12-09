function cases = generate_hp3d_cases(base_file)
%GENERATE_HP3D_CASES Genera los 100 casos del experimento H-P 3D.
%   El bucle exterior recorre r_L(i) y el interior a(j). El orden es:
%   (1,1), (1,2), ..., (1,10), (2,1), ..., (10,10).
%   Cada caso conserva una copia independiente de los parametros base.

    root_dir = get_project_root();
    if nargin < 1 || isempty(base_file)
        base_file = fullfile(root_dir, 'inputs', 'hp3d_base.json');
    end

    base_cases = load_parameter_sets(base_file);
    if numel(base_cases) ~= 1
        error('generate_hp3d_cases:InvalidBase', ...
              'El JSON base debe contener exactamente un juego de parametros.');
    end
    base_case = base_cases{1};

    % Malla uniforme en curvatura: 46, 42, ..., 10 m^(-1).
    curvature_values = 46:-4:10;
    rL_values = 1 ./ curvature_values;
    a_values = linspace(0.01, 0.02, 10);

    cases = cell(100, 1);
    run_index = 0;
    for i = 1:numel(rL_values)
        for j = 1:numel(a_values)
            run_index = run_index + 1;
            rl = rL_values(i);
            a = a_values(j);
            if rl <= a
                error('generate_hp3d_cases:InvalidGeometry', ...
                      'Se requiere r_L > a: r_L=%g, a=%g.', rl, a);
            end

            case_def = base_case;
            case_def.name = sprintf('i%02d_j%02d', i, j);
            case_def.sweep_i = i;
            case_def.sweep_j = j;
            case_def.a = a;
            case_def.rl = rl;
            case_def.zc = sqrt(rl^2 - a^2);
            cases{run_index} = case_def;
        end
    end
end
