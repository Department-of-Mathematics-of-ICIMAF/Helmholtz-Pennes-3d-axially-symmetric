function output_dir = create_run_output_dir(base_output_dir, params, metadata, run_index, model_type) %#ok<INUSD>
%CREATE_RUN_OUTPUT_DIR Crea una subcarpeta breve y unica para una corrida.
%   METADATA y MODEL_TYPE se conservan en la firma por compatibilidad.
%   Los valores de rl y a se redondean a tres cifras significativas.

    if isfield(params, 'rl') && ~isempty(params.rl)
        rl = params.rl;
    else
        rl = sqrt(params.zc^2 + params.a^2);
    end
    folder_name = sprintf('%03d_rl_%.3g_a_%.3g', ...
                          run_index, rl, params.a);
    output_dir = fullfile(base_output_dir, folder_name);
    suffix = 2;
    while exist(output_dir, 'dir')
        output_dir = fullfile(base_output_dir, sprintf('%s_%02d', folder_name, suffix));
        suffix = suffix + 1;
    end
    mkdir(output_dir);
end
