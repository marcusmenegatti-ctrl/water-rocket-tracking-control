function [delta, xc, sal] = controlador(t, x, xc, ref, Pc, pert_c, C, acc_med)
%CONTROLADOR  Una muestra del control en cascada (lazo externo + interno).
%   [delta, xc, sal] = controlador(t, x, xc, ref, Pc, pert_c, C)
%     t, x   : tiempo y estado medido (13x1)
%     xc     : estado del controlador (ver estado_controlador.m)
%     ref    : referencia (referencia.m)
%     Pc     : parametros del MODELO INTERNO del controlador (P con incertidumbre)
%     pert_c : lo que el controlador sabe de la perturbacion (solo v_w si
%              C.mide_viento). No incluye D_omega ni L_dist.
%     C      : config_control(...)
%     acc_med: aceleracion medida en I (acelerometro), xi2_dot real en t_k
%   f_omega, B_omega, qbar, m_T y v_rel se toman de aux de la planta
%   (dinamica_cohete) evaluada con el modelo interno: asi se usan los signos
%   de b_q = -b_r de la ec. (13) tal como los calcula la planta.

% Estimador de viento opcional (C.est_viento; solo si ~C.mide_viento). SUPUESTO.
usa_est = isfield(C, 'est_viento') && C.est_viento && ~C.mide_viento;
% C.vrel_solo (con observador): la estimacion del viento se usa SOLO para la
% direccion de vuelo relativa al aire v_hat del lazo externo (ec. 22); el modelo
% (f_omega, B_omega, F_a) sigue evaluado sin viento, como supone el observador
% (el efecto del viento esta en d_hat). Asi no se cuenta dos veces.
vrel_solo = usa_est && isfield(C, 'vrel_solo') && C.vrel_solo;
if usa_est
    if ~isfield(xc, 'vw_hat'), xc.vw_hat = zeros(3,1); end
    if ~vrel_solo, pert_c.v_w = xc.vw_hat; end
end
[~, a] = dinamica_cohete(t, x, zeros(3,1), Pc, pert_c);   % f_omega, B_omega (ec. 4)
vrel_ext = a.v_rel_I;
if vrel_solo, vrel_ext = x(4:6) - xc.vw_hat; end
R = a.R;
omega = x(10:12);

%% Lazo externo: n (ecs. 16, 24-27) o la orden fija de la prueba de signos
% Pendiente de fuerza normal y fuerza de aleta conocida para a_perp y
% alpha_t,d, ecs. (24)-(25) (ver C.CN_modelo en config_control.m)
a_fin = zeros(3,1); a_fin_dot = zeros(3,1); CNa_ef = [];
switch C.CN_modelo
    case 'hibrida'                                   % C_Na (prealimentacion) y C_Na,ef (realimentacion)
        CNa    = Pc.CN_alpha;
        l_cp   = Pc.x_cp   - a.x_CG;                 % l_cp = x_CP - x_CG(t)
        l_a    = Pc.x_alet - a.x_CG;                 % l_a  = x_aleta - x_CG(t)
        CNa_ef = Pc.CN_alpha*(1 - l_cp/l_a);
    case 'fuerza_aleta'
        CNa   = Pc.CN_alpha;                         % ec. (25)
        a_fin = a.B_xi*xc.delta_f;                   % B_xi_hat delta_bar (modelo interno, x_CG y qbar actuales)
        if C.dafin, a_fin_dot = a.B_xi*(xc.delta_prev - xc.delta_f)/C.tau_acc; end   % B_xi_hat d(delta_bar)/dt
    case 'trim'                                      % solo sensibilidad
        l_cp = Pc.x_cp   - a.x_CG;
        l_a  = Pc.x_alet - a.x_CG;
        CNa  = Pc.CN_alpha*(1 - l_cp/l_a);           % C_Nalpha,ef = C_Nalpha (1 - l_cp/l_a)
    case 'articulo_v1'                               % solo sensibilidad
        CNa = Pc.CN_alpha;
end
if isempty(C.n_fijo)
    r = ref.eval(t);
    % Realimentacion del lazo externo sin filtrar (para el filtro de nu_fb, opcion 'hibrida')
    nufb_raw = -C.Kp*(x(1:3) - r.xi) - C.Kd*(x(4:6) - r.dxi);
    % Lazo externo con CTA (C.externo = 'CTA'; por defecto 'PD'). SUPUESTO.
    % Por eje de I, con x1 = e_xi, x2 = eps_xi (misma ley que el lazo interno):
    %   nu_fb = -k1 [x1]^(1/3) - k2 [x2]^(1/2) + eta,  eta_dot = -k3 sign(x1) - k4 sign(x2).
    % Requiere C.tau_fb > 0: la n_dot analitica usa la derivada del filtro de
    % nu_fb, (nu_fb - nu_fb_bar)/tau_fb, y no la de la ley (no derivable en 0).
    ext_cta = isfield(C, 'externo') && strcmp(C.externo, 'CTA');
    if ext_cta
        if C.tau_fb <= 0 || ~strcmp(C.CN_modelo, 'hibrida'), error('controlador: C.externo = ''CTA'' requiere CN_modelo ''hibrida'' y tau_fb > 0'); end
        if ~isfield(xc, 'eta_ext'), xc.eta_ext = zeros(3,1); end
        sgnp = @(y, a) abs(y).^a.*sign(y);
        x1e = x(1:3) - r.xi; x2e = x(4:6) - r.dxi; ce = C.cta_ext;
        nufb_raw = -ce.k1.*sgnp(x1e, 1/3) - ce.k2.*sgnp(x2e, 1/2) + xc.eta_ext;
        eta_ext_dot = -ce.k3.*sign(x1e) - ce.k4.*sign(x2e);
    end
    if ~xc.fb_init, xc.nufb_f = nufb_raw; xc.fb_init = true; end
    % Aceleracion para la n_dot analitica (ver C.acc_modo en config_control.m).
    % Base: modelo de la ec. (2) sin B_xi delta ni D_xi.
    acc_mod = a.g_xi*a.T_m + a.F_a + a.G;
    if ~xc.acc_init, xc.acc_corr = acc_med - acc_mod; xc.acc_init = true; end   % delta = 0 hasta ahora
    switch C.acc_modo
        case 'modelo',  acc = acc_mod;                         % fuerza de aleta = perturbacion
        case 'delta_f', acc = acc_mod + a.B_xi*xc.delta_f;     % + fuerza de aleta con delta filtrada
        case 'medida',  acc = acc_mod + xc.acc_corr;           % + correccion lenta con el acelerometro
    end
    % Con observador, la aceleracion de la n_dot analitica incluye D_xi_hat
    if isfield(C, 'dhat_xi') && ~isempty(C.dhat_xi), acc = acc + C.dhat_xi(:); end
    % Aceleracion para nu_fb_dot en 'hibrida': sin fuerza de aleta si C.fb_sin_aleta
    if C.fb_sin_aleta, acc_fb = acc_mod; else, acc_fb = acc; end
    % Con el CTA externo se pasa la ley cruda del CTA (la que alimenta el
    % filtro de nu_fb, abajo), para que la n_dot analitica use su derivada exacta
    % (nu_fb - nu_fb_bar)/tau_fb.
    nufb_in = []; if ext_cta, nufb_in = nufb_raw; end
    [n, se] = lazo_externo(x(1:3), x(4:6), R, r, vrel_ext, a.m_T, a.qbar, CNa, Pc.g, C, acc, omega, a_fin, a_fin_dot, CNa_ef, xc.nufb_f, acc_fb, nufb_in);
    usa_dif = true;
else
    n = C.n_fijo(:)/norm(C.n_fijo);
    se = struct('e_xi', zeros(3,1), 'eps_xi', zeros(3,1), 'nu', zeros(3,1), ...
                'alpha_td', NaN, 'alpha_td_sin_sat', NaN, 'guarda', 0);
    usa_dif = false;
end

% Arranque suave (C.T_suave > 0; SUPUESTO): durante T_suave s desde la
% activacion, la referencia pasa de la nariz real en ese instante (n0, fija
% en I) a n con un polinomio quintico s(tau) (s, s', s'' = 0 en los extremos):
%   m = (1 - s) n0 + s n,  n_c = m/|m|,  n_c_dot = (I - n_c n_c') m_dot/|m|.
% Evita el escalon en n al activar el control.
suave = false;
if usa_dif && isfield(C, 'T_suave') && C.T_suave > 0
    if ~isfield(xc, 'n0') || isempty(xc.n0), xc.n0 = R(:,1); xc.t_act = t; end
    tau = (t - xc.t_act)/C.T_suave;
    if tau < 1
        suave = true;
        s  = 10*tau^3 - 15*tau^4 + 6*tau^5;
        sd = (30*tau^2 - 60*tau^3 + 30*tau^4)/C.T_suave;
        m  = (1 - s)*xc.n0 + s*n;  md = sd*(n - xc.n0) + s*se.ndot;
        n  = m/norm(m);
        se.ndot = (eye(3) - n*n.')*md/norm(m);
    end
end

%% Derivadas de n
%  'analitica' (por defecto): n_dot analitica (lazo_externo.m) y n_ddot con
%              un diferenciador de Levant de 1er orden sobre n_dot.
%  'levant2'  : n_dot y n_ddot con un Levant de 2o orden sobre n
%              (alternativa puramente numerica; ver config_control.m).
if usa_dif
    if ~xc.init
        % Inicializacion del diferenciador (solo en la 1a muestra): n_ddot0
        % por diferencia finita de un paso de la n_dot analitica, con el
        % estado predicho por el modelo interno con delta = 0 (el que se
        % aplico hasta ahora). NOTA: suponer n solidaria al cuerpo
        % (n_ddot = R[w x (w x n_B) + w_dot x n_B]) da un q_d_dot/r_d_dot
        % erroneo de ~150 rad/s^2 si el cohete se activa con alpha_t ~ 6 deg
        % (viento lateral durante la propulsion); el Levant tardaria ~0.4 s
        % en corregirlo.
        h  = 1e-4;
        dx = dinamica_cohete(t, x, zeros(3,1), Pc, pert_c);
        xh = x + h*dx;
        [~, ah] = dinamica_cohete(t + h, xh, zeros(3,1), Pc, pert_c);
        rh = ref.eval(t + h);
        acch = ah.g_xi*ah.T_m + ah.F_a + ah.G;
        % misma aceleracion que acc (arriba): incluye D_xi_hat si hay observador
        if isfield(C, 'dhat_xi') && ~isempty(C.dhat_xi), acch = acch + C.dhat_xi(:); end
        % Con el CTA externo, la ley cruda del CTA tambien en t + h (si solo
        % se corrige la llamada principal, la n_ddot inicial es erronea y el lazo diverge).
        nufb_h = [];
        if ext_cta
            nufb_h = -ce.k1.*sgnp(xh(1:3) - rh.xi, 1/3) - ce.k2.*sgnp(xh(4:6) - rh.dxi, 1/2) + xc.eta_ext + h*eta_ext_dot;
        end
        [nh, seh] = lazo_externo(xh(1:3), xh(4:6), ah.R, rh, ah.v_rel_I, ah.m_T, ah.qbar, ...
                                 CNa, Pc.g, C, acch, xh(10:12), ah.B_xi*xc.delta_f, [], CNa_ef, xc.nufb_f, [], nufb_h);
        nddot0 = (seh.ndot - se.ndot)/h;
        switch C.lev.modo
            case 'analitica', xc.z = [se.ndot, nddot0];
            case 'levant2',   xc.z = [n, (nh - n)/h, nddot0];
        end
        if suave                                   % arranque suave: n_c_dot = n_c_ddot = 0 en tau = 0
            switch C.lev.modo
                case 'analitica', xc.z = [se.ndot, zeros(3,1)];
                case 'levant2',   xc.z = [n, se.ndot, zeros(3,1)];
            end
        end
        xc.init = true;
    end
    switch C.lev.modo
        case 'analitica', ndot = se.ndot;    nddot = xc.z(:,2);
        case 'levant2',   ndot = xc.z(:,2);  nddot = xc.z(:,3);
    end
else
    ndot = zeros(3,1); nddot = zeros(3,1);      % n fija en I
end

%% Lazo interno (ecs. 28-35)
[delta, dxc, si] = lazo_interno(n, ndot, nddot, x, a.f_omega, diag(a.B_omega), ...
                                xc, xc.delta_prev, a.qbar, C);

%% Actualizacion de los estados del controlador (Euler, paso Ts)
if usa_dif
    switch C.lev.modo
        case 'analitica', xc.z = levant_d1(xc.z, se.ndot, C.lev.L, C.Ts, C.lev.lam1);
        case 'levant2',   xc.z = levant_d2(xc.z, n,       C.lev.L, C.Ts, C.lev.lam);
    end
end
xc.sigma_p = xc.sigma_p + C.Ts*dxc.sigma_p;
xc.eta = max(-dxc.eta_max, min(dxc.eta_max, xc.eta + C.Ts*dxc.eta));
% Se guarda delta_{k-1} ANTES de sobrescribirla. Es la deflexion que estaba
% aplicada cuando se midio acc_med (simular_duro.m mide con la aleta anterior) y la que
% debe restar el estimador de viento (abajo).
delta_ant = xc.delta_prev;
xc.delta_prev = delta;
if isempty(C.n_fijo)
    xc.acc_corr = xc.acc_corr + (C.Ts/C.tau_acc)*((acc_med - acc_mod) - xc.acc_corr);
    if C.tau_fb > 0
        xc.nufb_f = xc.nufb_f + (C.Ts/C.tau_fb)*(nufb_raw - xc.nufb_f);   % filtro de nu_fb
    end
    if ext_cta                                   % integrador del CTA externo, acotado (antienrollamiento, SUPUESTO)
        xc.eta_ext = max(-C.cta_ext.eta_max, min(C.cta_ext.eta_max, xc.eta_ext + C.Ts*eta_ext_dot));
    end
end
xc.delta_f = xc.delta_f + (C.Ts/C.tau_acc)*(delta - xc.delta_f);

% Estimador de viento (SUPUESTO; opcional). En la fase balistica, la fuerza
% especifica medida por el acelerometro, en B, es la aerodinamica:
%   m f_y = -qbar (C_D + C_Na) v/V - qbar C_Nd delta_r
%   m f_z = -qbar (C_D + C_Na) w/V - qbar C_Nd delta_e
% (arrastre a lo largo de -v_hat y fuerza normal del modo de rango completo).
% De ahi v_rel en B, v_w_med = xi2 - R v_rel, y un filtro de 1er orden
% (tau_w). Usa el modelo interno (nominal) y la deflexion ORDENADA en la muestra
% anterior, delta_{k-1} (acc_med se midio con esa deflexion).
if usa_est && a.qbar > C.qbar_min && isempty(C.n_fijo)
    fB = a.R.'*(acc_med - [0; 0; Pc.g]);
    k = a.qbar*(Pc.C_D + Pc.CN_alpha);
    sb = -(a.m_T*fB(2) + a.qbar*Pc.C_nd*delta_ant(3))/k;
    sa = -(a.m_T*fB(3) + a.qbar*Pc.C_nd*delta_ant(2))/k;
    sb = max(-0.5, min(0.5, sb)); sa = max(-0.5, min(0.5, sa));
    vrB = a.V*[sqrt(1 - sa^2 - sb^2); sb; sa];
    vw_med = x(4:6) - a.R*vrB;
    % Inicializacion con la medicion (C.vw_ini_n > 0; por defecto 0 = arranca en 0):
    % durante las primeras vw_ini_n muestras, v_w_hat es el promedio de las
    % mediciones directas; despues sigue el filtro de 1er orden. SUPUESTO.
    n_ini = 0; if isfield(C, 'vw_ini_n'), n_ini = C.vw_ini_n; end
    if ~isfield(xc, 'vw_n'), xc.vw_n = 0; end
    if xc.vw_n < n_ini
        xc.vw_hat = (xc.vw_n*xc.vw_hat + vw_med)/(xc.vw_n + 1);
        xc.vw_n = xc.vw_n + 1;
        % C.vw_err0 (opcional): error agregado a la primera estimacion (analisis de sensibilidad)
        if isfield(C, 'vw_err0') && xc.vw_n == n_ini, xc.vw_hat = xc.vw_hat + C.vw_err0(:); end
    else
        xc.vw_hat = xc.vw_hat + (C.Ts/C.tau_w)*(vw_med - xc.vw_hat);
    end
end

sal = si;
sal.n = n; sal.e_xi = se.e_xi; sal.eps_xi = se.eps_xi; sal.nu = se.nu;
sal.alpha_td = se.alpha_td; sal.alpha_td_sin_sat = se.alpha_td_sin_sat; sal.guarda = se.guarda;
sal.ndot = ndot;
sal.vrel_ext = vrel_ext;                                  % v_rel usada en el lazo externo (diagnostico)
if isfield(xc, 'vw_hat'), sal.vw_hat = xc.vw_hat; else, sal.vw_hat = NaN(3,1); end
end
