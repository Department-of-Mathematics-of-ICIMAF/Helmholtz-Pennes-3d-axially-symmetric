function plot_hp3d_matrices(matrices_file, output_dir, figure_visibility)
%PLOT_HP3D_MATRICES Genera una superficie 3D por cada matriz del experimento.
%   PLOT_HP3D_MATRICES() lee outputs/hp3d_matrices.mat y guarda las figuras
%   PNG en outputs/hp3d_matrix_plots. Las filas de cada matriz corresponden
%   a rL_values y las columnas a a_values, como en BUILD_HP3D_MATRICES.
%
%   PLOT_HP3D_MATRICES(MATRICES_FILE, OUTPUT_DIR, FIGURE_VISIBILITY) permite
%   cambiar el archivo, la carpeta de salida y la visibilidad ('on' u 'off').
%   La visibilidad por defecto es 'on'. Con 'off', las figuras se cierran
%   despues de guardarlas, lo que resulta util para ejecutar en un servidor.
%
%   No se supone un numero fijo de combinaciones: cada matriz numerica debe
%   tener exactamente numel(rL_values) filas y numel(a_values) columnas.
%
%   Ejemplos:
%       addpath('scripts');
%       plot_hp3d_matrices();
%       plot_hp3d_matrices([], [], 'off');

    root_dir = fileparts(fileparts(mfilename('fullpath')));
    if nargin < 1 || isempty(matrices_file)
        matrices_file = fullfile(root_dir, 'outputs', 'hp3d_matrices.mat');
    end
    if nargin < 2 || isempty(output_dir)
        output_dir = fullfile(root_dir, 'outputs', 'hp3d_matrix_plots');
    end
    if nargin < 3 || isempty(figure_visibility)
        figure_visibility = 'on';
    end
    figure_visibility = validatestring(figure_visibility, {'on', 'off'});

    if exist(matrices_file, 'file') ~= 2
        error('plot_hp3d_matrices:FileNotFound', ...
              'No se encontro el archivo de matrices: %s', matrices_file);
    end
    matrices = load(matrices_file);
    required_fields = {'a_values', 'rL_values'};
    for k = 1:numel(required_fields)
        if ~isfield(matrices, required_fields{k})
            error('plot_hp3d_matrices:MissingCoordinates', ...
                  'El archivo no contiene el campo %s.', required_fields{k});
        end
    end

    a_values = matrices.a_values;
    rL_values = matrices.rL_values;
    validate_coordinates(a_values, 'a_values');
    validate_coordinates(rL_values, 'rL_values');
    n_a = numel(a_values);
    n_rL = numel(rL_values);
    expected_size = [n_rL, n_a];

    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    excluded_fields = {'a_values', 'rL_values', 'missing_cases', 'summary_file'};
    field_names = fieldnames(matrices);
    plotted_count = 0;
    for k = 1:numel(field_names)
        field_name = field_names{k};
        if any(strcmp(field_name, excluded_fields))
            continue
        end

        values = matrices.(field_name);
        if ~isnumeric(values) || ~ismatrix(values)
            continue
        end
        if ~isreal(values)
            error('plot_hp3d_matrices:ComplexMetric', ...
                  'La metrica %s debe contener valores reales.', field_name);
        end
        if ~isequal(size(values), expected_size)
            error('plot_hp3d_matrices:SizeMismatch', ...
                  ['La matriz %s tiene tamano %s; se esperaba [%d %d] ' ...
                   'a partir de rL_values y a_values.'], ...
                  field_name, mat2str(size(values)), n_rL, n_a);
        end

        [A, RL] = meshgrid(a_values, rL_values);
        fig = figure('Name', field_name, 'NumberTitle', 'off', ...
                     'Color', 'w', 'Visible', figure_visibility);
        surf(A, RL, values, 'EdgeColor', 'none');
        shading interp;
        axis tight;
        grid on;
        box on;
        view(3);
        xlabel('a');
        ylabel('r_L', 'Interpreter', 'tex');
        zlabel(field_name, 'Interpreter', 'tex');
        title(field_name, 'Interpreter', 'tex');
        colorbar;
        colormap(fig, parula(256));
        set(gca, 'FontSize', 11);

        print(fig, fullfile(output_dir, [field_name, '.png']), '-dpng', '-r150');
        plotted_count = plotted_count + 1;

        if strcmp(figure_visibility, 'off')
            close(fig);
        end
    end

    if plotted_count == 0
        error('plot_hp3d_matrices:NoMetrics', ...
              'No se encontraron matrices para representar en %s.', matrices_file);
    end
    fprintf('Se generaron %d superficies en: %s\n', plotted_count, output_dir);
end

function validate_coordinates(values, field_name)
% Comprueba que los ejes sean vectores numericos reales y finitos.
    if ~isnumeric(values) || ~isvector(values) || isempty(values) || ...
            ~isreal(values) || any(~isfinite(values(:)))
        error('plot_hp3d_matrices:InvalidCoordinates', ...
              'El campo %s debe ser un vector numerico real y finito.', field_name);
    end
end
