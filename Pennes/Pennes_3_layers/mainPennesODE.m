% Programa para resolver la ecuacion de Pennes en un tejido de 3 capas.
%
% rho_d(x,y,z) c_d(x,y,z) (dT/dt) - k_d(x,y,z) Delta T = Q_e(x,y,z,t)
% (x,y,z) en Omega, t en [0,t_f]
% Q_e(x,y,z,t) = Q(x,y,z) I_s(t)
% Q(x,y,z) = mu_d(x,y,z) |u(x,y,z)|^2 / (rho_d(x,y,z) c_d(x,y,z))
%
% Condicion inicial: T(x,y,z,0) = T_b
% Frontera Dirichlet: T = T_b en Abajo, Derecha, Arriba.
%
% -------------------------------------------------------------------------
% DESCRIPCION GENERAL
% -------------------------------------------------------------------------
% Este script construye y resuelve la ecuacion de Pennes en un dominio
% axisimetrico multiparche usando Isogeometric Analysis (IgA).
%
% El flujo de trabajo es:
%   1) Cargar el campo Q generado por Helmholtz (fichero .mat).
%   2) Definir la geometria, el espacio multiparche y las condiciones de
%      frontera.
%   3) Construir las matrices IgA de masa y rigidez.
%   4) Resolver el sistema de EDOs con ode15s.
%   5) Postprocesar la solucion en el instante tstop y, opcionalmente,
%      generar figuras 2D/3D.
%
% -------------------------------------------------------------------------
% ENTRADAS (ARGUMENTOS OPCIONALES)
% -------------------------------------------------------------------------
%   filenameQ : (char/string)
%               Ruta al fichero .mat que contiene la estructura Qdata con
%               los coeficientes del campo Q por parche.
%               Por defecto: '../Q_data/Q.mat'.
%
%   tf        : (double)
%               Tiempo final de simulacion.
%               Por defecto: 60.
%
%   tstop     : (double)
%               Instante en el que se apaga la fuente Q_e (I_s(t)=0 para
%               t>tstop). Tambien se usa para el postprocesado principal.
%               Por defecto: 30.
%
%   npts      : (double)
%               Numero de puntos por direccion parametrica usado en la
%               cuadratura para construir las matrices IgA.
%               Por defecto: 50.
%
%   theta     : (double)
%               Parametro de rotacion usado por geometria_pennes.
%               Por defecto: pi/2.
%
%   make_plots: (logical)
%               Si es true, genera y guarda las figuras 3D y 2D.
%               Por defecto: true.
%
%   output_dir: (char/string)
%               Carpeta donde se guardan las figuras.
%               Por defecto: '../outputs'.
%
%   R, a, rl  : (double)
%               Parametros geometricos del problema. Se guardan en la
%               estructura de salida para facilitar postprocesados.
%               Por defecto: R=0.1, a=0.01, rl=1/30.
%
%   n1        : (double)
%               Parametro de refinamiento usado por geometry_from_Helmholtz
%               y por problemaPennes.
%               Por defecto: 15.
%
%   quarter_points : (matriz N x 6 o N x 2, opcional)
%                Puntos de presion fraccionada procedentes de Helmholtz.
%                Si tiene 6 columnas, su formato es:
%                  [rho, z, |u|, numero_de_parche, xi, eta]
%                Si tiene 2 columnas, su formato es [rho, z].
%                Cuando se proporciona, se evalua T(rho,z) en t = tstop
%                usando las coordenadas parametricas disponibles.
%                Por defecto: [] (no se evaluan puntos extra).
%
%   last_max_helm  : (double, vector)
%                Vector con el maximo global del perfil de Helmholtz en el
%                eje. La primera componente es la coordenada z donde se
%                alcanza ese maximo. El nombre del argumento se conserva
%                por compatibilidad. La funcion evalua la temperatura de
%                Pennes en el punto (0, z) en t = tstop.
%                Por defecto: [] (no se evalua).
%
% -------------------------------------------------------------------------
% SALIDA
% -------------------------------------------------------------------------
%   result   : (struct) Estructura con los resultados principales:
%                .alpha               : (Nt x Ndof) Coeficientes IgA en el
%                                       tiempo.
%                .tiempo              : (Nt x 1) Instantes de tiempo.
%                .R, .a, .rl          : Parametros geometricos.
%                .tf, .tstop, .theta  : Parametros de tiempo/rotacion.
%                .ultimo_max_local    : (struct) Informacion del maximo
%                                       global de T(z) en el perfil del eje
%                                       y de la T en el z del maximo de
%                                       Helmholtz. Nombre conservado por
%                                       compatibilidad.
%                .T_quarter_helmholtz : (struct) Temperaturas en los
%                                       quarter_points (si se pasaron).
%                .filenameQ_loaded    : Ruta del fichero Q cargado.
%
% -------------------------------------------------------------------------
% NOTAS
% -------------------------------------------------------------------------
%   - Si no se pasan argumentos, el comportamiento es compatible con la
%     version interactiva original (se piden filenameQ, tf y tstop).
%   - Las unidades y convenios de signo se mantienen respecto al codigo
%     original.
%   - El postprocesado grafico es opcional (make_plots).
%   - La fuente Q_e se apaga para t>tstop mediante eval_lado_derecho.
%   - Existe un bloque comentado para graficar la evolucion temporal en el
%     ultimo maximo local y en el maximo de Helmholtz (actualmente desactivado).
%   - Se incluye ademas un bloque para graficar el campo Q en 2D/3D (ver
%     comentarios en el codigo).
%   - Existe una version alternativa de matrices IgA (matricesIgAbasicas3D de
%                     Pennes; ver bloque comentado en el codigo).
%
% -------------------------------------------------------------------------
% EJEMPLO DE USO
% -------------------------------------------------------------------------
%   % Usar todos los valores por defecto (pide filenameQ, tf y tstop)
%   res = mainPennesODE();
%
%   % Ejecucion no interactiva con Q propio y sin figuras
%   res = mainPennesODE('Q.mat', 60, 30, 50, pi/2, false);
%
%   % Ejecucion con puntos de presion fraccionada y maximo de Helmholtz
%   res = mainPennesODE('Q.mat', 60, 30, 50, pi/2, false, '../outputs', ...
%                       0.1, 0.01, 1/30, 15, quarter_points, last_max);
%
% -------------------------------------------------------------------------
% DEPENDENCIAS PRINCIPALES
% -------------------------------------------------------------------------
%   GeoPDEs / NURBS toolbox:
%   geo_load, geo_read, nrbderiv, nrbtform, nrbkntins, nrbdegelev,
%   op_f_v_tp, op_gradu_gradv_tp, op_u_v_tp, msh_collected,
%   msh_evaluate_col, space_vector, sp_collected, sp_drchlt_l2_proj,
%   sp_eval, sp_precompute, sp_precompute_param, sp_scalar,
%   sp_to_vtk, sp_vector.
%
%   Funciones locales del proyecto:
%   geometria_pennes, geometry_from_Helmholtz, problemaPennes,
%   ShoenbergparaPennes_lentecurva, k_dSmoothShoenbergPto,
%   rho_dxc_dSmoothShoenbergPto, matricesIgAbasicas3D,
%   select_drchlt_dofs, eval_q, eval_lado_derecho, sp_eval,
%   plot_3D_cylinder_1, ultimo_maximo_local, eval_T_en_rhoz
%
% -------------------------------------------------------------------------

function result = mainPennesODE(filenameQ, tf, tstop, npts, theta, make_plots, output_dir, R, a, rl, n1, quarter_points, last_max_helm)
% mainPennesODE  Resuelve Pennes y devuelve resultados en una estructura.
%
%   result = mainPennesODE(filenameQ, tf, tstop, npts, theta, make_plots, ...
%                          output_dir, R, a, rl, n1)
%
%   Todos los argumentos son opcionales. Si se omiten, se usan los valores
%   por defecto del script original.

if nargin < 1 || isempty(filenameQ)
    filenameQ = '../Q_data/Q.mat';
end
if nargin < 2 || isempty(tf)
    tf = 60;
end
if nargin < 3 || isempty(tstop)
    tstop = 30;
end
if nargin < 4 || isempty(npts)
    npts = 50;
end
if nargin < 5 || isempty(theta)
    theta = pi/2;
end
if nargin < 6 || isempty(make_plots)
    make_plots = true;
end
if nargin < 7 || isempty(output_dir)
    output_dir = '../outputs';
end
if nargin < 8 || isempty(R)
    R = 0.1;
end
if nargin < 9 || isempty(a)
    a = 0.01;
end
if nargin < 10 || isempty(rl)
    rl = 1/30;
end
if nargin < 11 || isempty(n1)
    n1 = 50;
end
if nargin < 12
    quarter_points = [];
end
if nargin < 13
    last_max_helm = [];
end

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

T_b=37;
z1=0.004;
z2=0.013;
z3=0.023;
zmin=0;
Q=[0.03,0.12];

[geometry,boundaries,interfaces,boundary_interfaces] = geometria_pennes(Q(1),Q(2),a,R,rl,zmin,theta);
[geometry,n_boundaries]=geometry_from_Helmholtz(geometry,n1);
geometry = geo_load(geometry);
[knots, zeta] = kntrefine(geometry(1).nurbs.knots, [npts-1 npts-1], [3 3], [2 2]);

[knots1, ~, degree1] = kntrefine(geometry(1).nurbs.knots, [npts-1 npts-1], [3 3], [2 2]);
[knots2, ~, degree2] = kntrefine(geometry(2).nurbs.knots, [npts-1 npts-1], [3 3], [2 2]);
[knots3, ~, degree3] = kntrefine(geometry(3).nurbs.knots, [npts-1 npts-1], [3 3], [2 2]);
knots4={knots3{1},knots1{2}};
knots5={knots1{1},knots1{2}};
knots6={knots2{1},knots1{2}};

knots={knots1,knots2,knots3,knots4,knots5,knots6};

nknots=numel(knots);
for i=1:nknots
    knots{i}=kntdegelev(knots{i},[1,1]);
end

[rule1,rule2,rule3,rule4,rule5,rule6,msh1,msh2,msh3,msh4,msh5,msh6,sp1,sp2,sp3,sp4,sp5,sp6,spaces,msh]=problemaPennes(knots,n_boundaries,boundaries,geometry,interfaces,boundary_interfaces,n1);

% Cargar el campo Q desde fichero
if ~isfile(filenameQ)
    error('No se encontro el fichero Q: %s', filenameQ);
end
loaded = load(filenameQ);
if ~isfield(loaded, 'Qdata')
    error('El fichero %s no contiene la variable Qdata.', filenameQ);
end
Qdata = loaded.Qdata;
if ~isfield(Qdata, 'geometry')
    error('El fichero %s no contiene la geometria usada para calcular Q.', filenameQ);
end
geometry_Q = Qdata.geometry;
if ~geo_load_check(geometry_Q, geometry)
    error(['La geometria de Q.mat no coincide con la geometria de Pennes. ' ...
           'Use el Q.mat generado por el orquestador para este caso o ajuste los parametros.']);
end
fprintf('Cargado Q desde: %s\n', filenameQ);

[rho_dcoef,c_dcoef,k_dcoef,knots]=ShoenbergparaPennes_lentecurva(50,3,z1,z2,z3,zmin,R,0);

%
% Calcular las matrices IgA de masa y rigidez del espacio de aproximacion multipatch
fprintf('----------------------------------------------------------------\n')
fprintf('Calculo de las matrices IgA multipatch de masa y rigidez\n')
fprintf('----------------------------------------------------------------\n')
tic
k_dfun       = @(rho,z) k_dSmoothShoenbergPto(rho,z,3,knots,k_dcoef);
rho_dxc_dfun = @(rho,z) rho_dxc_dSmoothShoenbergPto(rho,z,3,knots,rho_dcoef,c_dcoef);

[M_0, K_0, K_d,alpha_d,q]=matricesIgAbasicas3D(k_dfun,rho_dxc_dfun,Qdata,sp1,sp2,sp3,sp4,sp5,sp6,msh1,msh2,msh3,msh4,msh5,msh6,spaces,T_b);

fprintf('Tiempo de calculo de las matrices IgA %f\n',toc)

%Condiciones de Dirichlet homogeneas en todo menos en la superficie de contacto con el fluido
drchlt_dofs=[];
for iref = [2,3,4,6]
    drchlt_dofs = union (drchlt_dofs, spaces{iref}.boundary(5).dofs);
end

%Condicion iniciales
alpha_0_inicial = zeros(spaces.ndof, 1);
alpha_0_inicial(drchlt_dofs) = T_b;
alpha_0_inicial(setdiff(1:spaces.ndof, drchlt_dofs)) = T_b;

% Resolver el problema de Pennes
% Utilizaremos el solver ode15s para resolver el problema de Pennes. Seleccionaremos un vector de tiempos de 0 a tf con un paso de tiempo de tf/100.

% Parametros del solver
ATol = 1.0e-9*ones(spaces.ndof,1);
ATol(drchlt_dofs) = 1e-12;

RTol = 1.0e-10; 
opts = odeset('RelTol',RTol,'AbsTol',ATol,'Mass',M_0,'Jacobian',-K_0);

t_in = 0;
N= 100;
step = (tf- t_in)/N;

% Construccion del sistema de EDOs
% Seleccion del solver
tic
solver_name = 'ode15s';
[tiempo,alphaI0,S]= ode15s(@(t, alpha_0) eval_lado_derecho(t, alpha_0, tstop, K_0, K_d, alpha_d, q),0:step:tf, alpha_0_inicial, opts);

% solver_name = 'ode15i';
% alpha_0_inicial=alpha_0_inicial-M_0\q;
%[tiempo,alphaI0,S]= ode15i(@(t, alpha_0) eval_lado_derecho(t, alpha_0, tstop, K_0, K_d, alpha_d, q),0:step:tf, alpha_0_inicial, opts);

% [t, alphaI0] = ode15i(@(t, alpha_0, dalpha_0_dt) Pennes_rhs(t, alpha_0, dalpha_0_dt, tstop, M_0, K_0, K_d, alpha_d, q), [t_in, tf], alpha_0_inicial, zeros(spaces.ndof,1), opts);
% alpha_0_inicial=alpha_0_inicial+M_0\(K_0*alpha_0_inicial+q);

% [t,alphaI0]= ode15s(@(t, alpha_0) eval_lado_derecho(t, alpha_0, tstop, K_0, K_d, alpha_d, q),tspan, alpha_0_inicial, opts);

% solver_name = 'ode23tb';
% [tiempo,alphaI0,S]= ode23tb(@(t, alpha_0) eval_lado_derecho(t, alpha_0, tstop, K_0, K_d, alpha_d, q),0:step:tf, alpha_0_inicial, opts);
solver_time = toc;

fprintf('Metodo de solucion %s\n',solver_name)
fprintf('Elapsed time is %g seconds.\n',solver_time)
fprintf('Number of successful steps = %i\n',S(1))
fprintf('Number of failed attemps = %i\n',S(2))
fprintf('Number of evaluations of the right hand side F(t,y)= %i\n',S(3))
fprintf('Number of evaluations of the Jacobian dF(t,y)/dy =%i\n',S(4))
fprintf('Number of LU decompositions = %i\n',S(5))
fprintf('Number of solutions of linear systems = %i\n',S(6))
fprintf('time to solve de ODE systems = %e\n',solver_time)

alpha=zeros(size(alphaI0,1),spaces.ndof);
alpha(:,setdiff(1:spaces.ndof,drchlt_dofs))=alphaI0(:,setdiff(1:spaces.ndof,drchlt_dofs));
alpha(:, drchlt_dofs) = T_b;

% -------------------------------------------------------------------------
% Maximo global del perfil T(z) en t = tstop
% -------------------------------------------------------------------------
npoints_prof = 2000;
z_p     = linspace(0, 1, npoints_prof);
pts_prof = {z_p, z_p};

[~, j_tstop] = min(abs(tiempo - tstop));

% Perfil en el eje rho=0: parches 1 (bottom) y 2 (top)
Z1 = []; T1 = [];
Z2 = []; T2 = [];
try
    [T1v, F1] = sp_eval(alpha(j_tstop, space.gnum{1}), space.sp_patch{1}, geometry(1), pts_prof);
    Z1 = squeeze(F1(2,:,:));
    T1 = squeeze(T1v);
catch
    % fallback por si la evaluacion en eje degenera
end
try
    [T2v, F2] = sp_eval(alpha(j_tstop, space.gnum{2}), space.sp_patch{2}, geometry(2), pts_prof);
    Z2 = squeeze(F2(2,:,:));
    T2 = squeeze(T2v);
catch
end

Zcat = [Z1(:); Z2(:)];
Tcat = [T1(:); T2(:)];

% Filtrar puntos no validos
keep = isfinite(Zcat) & isfinite(Tcat);
Zcat = Zcat(keep);
Tcat = Tcat(keep);

% --- (a) Maximo global del perfil muestreado en el eje ---
% Los nombres de variables y campos se conservan por compatibilidad.
[T_max_local, idx_max] = max(Tcat);
Z_max_local = Zcat(idx_max);

% --- (c) T en el punto del maximo de Helmholtz ---
T_en_last_max_helm = NaN;
Z_last_max_helm = NaN;
if ~isempty(last_max_helm)
    Z_last_max_helm = last_max_helm(1);
    T_en_last_max_helm = eval_T_en_rhoz(0, Z_last_max_helm, alpha(j_tstop,:), space, geometry);
end

ultimo_max_local = struct( ...
    't_eval',              tiempo(j_tstop), ...
    'Z_max_local',         Z_max_local, ...
    'T_max_local',         T_max_local, ...
    'Z_last_max_helmholtz', Z_last_max_helm, ...
    'T_en_last_max_helmholtz', T_en_last_max_helm, ...
    'Z_perfil',            Zcat, ...
    'T_perfil',            Tcat);

fprintf('\n[tstop=%.4g s]\n', tiempo(j_tstop));
fprintf('  Maximo global eje : T=%.4f en Z=%.4g\n', T_max_local, Z_max_local);
if ~isnan(Z_last_max_helm)
    fprintf('  En Z de maximo Helmholtz (Z=%.4g): T=%.4f\n', ...
            Z_last_max_helm, T_en_last_max_helm);
end

% -------------------------------------------------------------------------
% Temperatura en los quarter_points de Helmholtz (si se proporcionaron)
% -------------------------------------------------------------------------
T_quarter_helmholtz = struct( ...
    't_eval', tiempo(j_tstop), ...
    'rho',    zeros(0,1), ...
    'z',      zeros(0,1), ...
    'T',      zeros(0,1), ...
    'patch',  zeros(0,1), ...
    'xi',     zeros(0,1), ...
    'eta',    zeros(0,1));

if ~isempty(quarter_points)
    nq = size(quarter_points,1);
    rho_q = quarter_points(:,1);
    z_q   = quarter_points(:,2);
    T_q   = NaN(nq,1);
    for k = 1:nq
        T_q(k) = eval_T_en_rhoz(rho_q(k), z_q(k), alpha(j_tstop,:), space, geometry);
    end
    T_quarter_helmholtz.rho = rho_q;
    T_quarter_helmholtz.z   = z_q;
    T_quarter_helmholtz.T   = T_q;
    if size(quarter_points,2) >= 6
        T_quarter_helmholtz.patch = quarter_points(:,4);
        T_quarter_helmholtz.xi    = quarter_points(:,5);
        T_quarter_helmholtz.eta   = quarter_points(:,6);
    else
        T_quarter_helmholtz.patch = NaN(nq,1);
        T_quarter_helmholtz.xi    = NaN(nq,1);
        T_quarter_helmholtz.eta   = NaN(nq,1);
    end

    fprintf('\nTemperatura en quarter_points (tstop=%.4g s):\n', tiempo(j_tstop));
    fprintf('  %-4s %-10s %-10s %-6s %-10s\n', 'k', 'rho', 'z', 'patch', 'T');
    for k = 1:nq
        fprintf('  %-4d %-10.4g %-10.4g %-6d %-10.4f\n', ...
                k, T_quarter_helmholtz.rho(k), T_quarter_helmholtz.z(k), ...
                T_quarter_helmholtz.patch(k), ...
                T_quarter_helmholtz.T(k));
    end
    
end

% -------------------------------------------------------------------------
% (Opcional) Graficar la evolucion temporal en los puntos de interes
% -------------------------------------------------------------------------
% Descomentar el siguiente bloque si se desea graficar T(t) en el ultimo
% maximo local y en el maximo de Helmholtz. Por defecto esta desactivado
% para no ralentizar la ejecucion en lotes grandes.
%
% figure;
% hold on;
% T_t_lastmax = zeros(size(tiempo));
% T_t_helmmax = zeros(size(tiempo));
% for jt = 1:numel(tiempo)
%     T_t_lastmax(jt) = eval_T_en_rhoz(0, Z_max_local, alpha(jt,:), space, geometry);
%     if ~isnan(Z_last_max_helm)
%         T_t_helmmax(jt) = eval_T_en_rhoz(0, Z_last_max_helm, alpha(jt,:), space, geometry);
%     else
%         T_t_helmmax(jt) = NaN;
%     end
% end
% plot(tiempo, T_t_lastmax, 'LineWidth', 2);
% plot(tiempo, T_t_helmmax, 'LineWidth', 2);
% xlabel('t'); ylabel('T');
% legend('Ultimo maximo local', 'Maximo Helmholtz');
% title('Evolucion temporal de la temperatura');
% grid on;

% -------------------------------------------------------------------------
% Postprocesado grafico (2D y 3D)
% -------------------------------------------------------------------------
if make_plots
    % 3D en tstop
    vtk_pts = {linspace(0, 1, 50), linspace(0, 1, 50), linspace(0, 1, 50)};
    plot_3D_cylinder_1(alpha(j_tstop,:), geometry, space, vtk_pts, theta);
    title('Temperatura 3D');
    if ~exist(output_dir, 'dir'); mkdir(output_dir); end
    saveas(gcf, fullfile(output_dir, '3D.fig'));

    % 2D en tstop (plano rho-z)
    [Tplot, Rho, Z] = deal([]);
    pts2d = {linspace(0,1,80), linspace(0,1,80)};
    figure;
    hold on;
    for patch = 1:n_patch
        [Tpv, Fpv] = sp_eval(alpha(j_tstop, space.gnum{patch}), space.sp_patch{patch}, geometry(patch), pts2d);
        [Rpv, Zpv] = deal(squeeze(Fpv(1,:,:)), squeeze(Fpv(2,:,:)));
        surf(Rpv, Zpv, Tpv, 'EdgeColor', 'none');
    end
    view(2); axis equal tight; colorbar;
    title('Temperatura 2D');
    xlabel('\rho'); ylabel('z');
    saveas(gcf, fullfile(output_dir, '2D.fig'));
end

% -------------------------------------------------------------------------
% (Opcional) Graficar el campo Q en 2D/3D
% -------------------------------------------------------------------------
% Descomentar para visualizar el campo Q cargado desde filenameQ.
% figure;
% hold on;
% for patch = 1:n_patch
%     Qv = eval_q(Qdata, patch, pts2d{1}, pts2d{2});
%     [Fpv] = sp_eval(zeros(size(space.gnum{patch})), space.sp_patch{patch}, geometry(patch), pts2d);
%     [Rpv, Zpv] = deal(squeeze(Fpv(1,:,:)), squeeze(Fpv(2,:,:)));
%     surf(Rpv, Zpv, Qv, 'EdgeColor', 'none');
% end
% view(2); axis equal tight; colorbar;
% title('Campo Q');
% xlabel('\rho'); ylabel('z');

% -------------------------------------------------------------------------
% Guardar resultados en estructura de salida
% -------------------------------------------------------------------------
result = struct();
result.alpha = alpha;
result.tiempo = tiempo;
result.R = R;
result.a = a;
result.rl = rl;
result.tf = tf;
result.tstop = tstop;
result.theta = theta;
result.ultimo_max_local = ultimo_max_local;
result.T_quarter_helmholtz = T_quarter_helmholtz;
result.filenameQ_loaded = filenameQ;

% Tambien guardar en base para compatibilidad con flujos previos
assignin('base', 'pennes_results', result);

% -------------------------------------------------------------------------
% Figuras adicionales (legacy)
% -------------------------------------------------------------------------
if make_plots
    max_value_g = 0;

    t_eval = 30;
    [~,j]  = min(abs(tiempo - t_eval));
    for patch = 1:n_patch
        [Taprox, F] = sp_eval (alpha(j,space.gnum{patch}), space.sp_patch{patch}, geometry(patch), pts);
        [Rho, Z]  = deal(squeeze(F(1,:,:)), squeeze(F(2,:,:)));
        max_value_g = max(max_value_g, max(Taprox(:)));
    end
    
    max_value_g = max(T_b, max_value_g);
    
    for patch = 1:n_patch
        [Taprox, F] = sp_eval (alpha(j,space.gnum{patch}), space.sp_patch{patch}, geometry(patch), pts);
        [Rho, Z]  = deal(squeeze(F(1,:,:)), squeeze(F(2,:,:)));
    
        s1=subplot(2,n_patch,patch);
        surf(Rho,Z,Taprox,'EdgeColor','none','Facecolor','interp')
        view(0,90);
        colorbar
        axis equal
        axis tight
        caxis(s1,[T_b,max_value_g]);
    end
    saveas(gcf,fullfile(outdir,'3D.fig'))
    
    [X,Y,Z]=cylinder(linspace(0,pi/2,200),200);
    X=R*X;
    Y=R*Y;
    Z=0.1*Z;
    for k=1:n_patch
        [Taprox,F] = sp_eval (alpha(j,space.gnum{k}), space.sp_patch{k}, geometry(k), pts);
        [Rho, Z_cyl] = deal(squeeze(F(1,:,:)), squeeze(F(2,:,:)));
        Taprox=squeeze(Taprox);
        Tap3D=kron(Taprox,ones(1,1,100));
        XX=kron(Rho,ones(1,1,100));
        ZZ=kron(Z_cyl,ones(1,1,100));
        Ang=linspace(theta-pi/2,theta,100);
        Ang=kron(Ang,ones(200,200));
        Ang=permute(Ang,[1,3,2]);
        
        h = surf(XX.*cos(Ang),XX.*sin(Ang),ZZ,Tap3D);
        set(h,'EdgeColor','none','FaceColor','interp');
        view(45,45);
        axis equal
        axis off
        hold on
        caxis([T_b,max_value_g]);
        colorbar
    end
    saveas(gcf,fullfile(outdir,'2D.fig'))
    
    fprintf('Guardadas: %s y %s\n', ...
            fullfile(outdir,'3D.fig'), fullfile(outdir,'2D.fig'));
end
end
