function fig = activate_figure(fig, visibility)
%ACTIVATE_FIGURE Crea o activa una figura con la visibilidad indicada.
%   Evita pasar pares parametro-valor a FIGURE con identificadores
%   numericos, una sintaxis no admitida por algunas versiones de MATLAB
%   y Octave. Si la figura ya existe, la hace actual sin mostrarla antes
%   de aplicar la visibilidad solicitada.
    if ishghandle(fig, 'figure')
        set(0, 'CurrentFigure', fig);
        set(fig, 'Visible', visibility);
    else
        fig = figure(fig);
        set(fig, 'Visible', visibility);
    end
end
