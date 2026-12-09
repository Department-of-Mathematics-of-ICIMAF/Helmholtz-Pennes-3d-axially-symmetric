function rhoxy = rhosmoothShoenbergPto(x, y, ksp, knots, rhocoef)
%RHOSMOOTHSHOENBERGPTO Evalua la aproximacion spline de la densidad.
%   RHOXY = RHOSMOOTHSHOENBERGPTO(X, Y, KSP, KNOTS, RHOCOEFF) evalua
%   rho_s(y) = sum_i rhocoef_i*B_i^ksp(y) en cada par (X(i,j),Y(i,j)).
%   La densidad no depende de X; X solo determina, junto con Y, el tamanio
%   de la matriz de salida. KSP es el orden de los B-splines.

[n, m] = size(x);
rhoxy = zeros(n, m);
for i = 1:n
    for j = 1:m
        Bmat = spcol(knots, ksp, y(i,j));
        rhoxy(i,j) = Bmat*rhocoef;
    end
end
end
