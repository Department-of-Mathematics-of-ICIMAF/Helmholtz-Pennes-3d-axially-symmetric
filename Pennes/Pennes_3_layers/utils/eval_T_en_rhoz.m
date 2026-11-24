function [T, patch_used] = eval_T_en_rhoz(alpha_row, space, geometry, rho, z)
% Evalua la temperatura en (rho, z) invirtiendo en cada patch.
% alpha_row: fila de coeficientes (1 x Ndof) para un instante.
    T = NaN;
    patch_used = NaN;
    [xi, eta, patch, ~] = invert_point_in_patch(geometry, rho, z);
    if isnan(patch)
        warning('eval_T_en_rhoz: punto (rho=%.4g, z=%.4g) fuera de los patches', rho, z);
        return;
    end
    T = sp_eval(alpha_row(space.gnum{patch}), space.sp_patch{patch}, ...
                geometry(patch), {xi, eta});
    patch_used = patch;
end