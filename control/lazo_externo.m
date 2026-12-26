function [n, sal] = lazo_externo(xi1, xi2, R, ref, v_rel, m_T, qbar, CNa, g, C, acc, omega, a_fin, a_fin_dot, CNa_ef, nufb_f, acc_fb, nufb_raw_in)
%LAZO_EXTERNO  Direccion deseada n del eje X_B (seccion III-A, ecs. 16-26).
%   [n, sal] = lazo_externo(xi1, xi2, R, ref, v_rel, m_T, qbar, CNa, g, C, acc, omega, a_fin, a_fin_dot, CNa_ef, nufb_f, acc_fb, nufb_raw_in)
%     acc_fb   : (opcional, 'hibrida') aceleracion para nu_fb_dot (sin fuerza de aleta)
%     nufb_f   : (opcional, 'hibrida') realimentacion nu_fb filtrada (estado del controlador)
%     nufb_raw_in : (opcional) ley cruda que alimenta el filtro de nu_fb (CTA externo).
%                Vacio o ausente: la ley PD -Kp e - Kd eps.
%     xi1, xi2 : posicion y velocidad en I (NED)
%     R        : rotacion B -> I (ec. 5), solo para el caso V < V_min
%     ref      : struct con xi, dxi, ddxi, dddxi (trayectoria deseada en t)
%     v_rel    : velocidad relativa al aire en I, xi2 - v_w (texto ec. 21)
%     m_T      : masa total; qbar = 1/2 rho V^2 S_ref [N]; CNa = C_Nalpha
%     g        : gravedad; C = config_control(...)
%     acc      : (opcional) aceleracion del modelo SIN la fuerza de aleta,
%                g_xi T_m + F_a + G (ec. 2 sin B_xi delta ni D_xi)
%     omega    : (opcional) [p;q;r], solo para n_dot en el caso V < V_min
%     a_fin    : (opcional) fuerza de aleta especifica conocida B_xi_hat*delta_bar
%                en I (entra en Gamma, ec. 19, y en a_perp, ec. 24). Por defecto 0.
%     a_fin_dot: (opcional) su derivada, para la n_dot analitica. Por defecto 0.
%     CNa_ef   : (opcional) C_Nalpha,ef = C_Nalpha (1 - l_cp/l_a), solo en la opcion 'hibrida'.
%   Salida: n (3x1, unitario, en I) y sal (struct con magnitudes intermedias).
%   Si se da acc, sal.ndot es la derivada analitica de n (ver final).

G = [0; 0; g];                                  % G (texto ec. 2), NED
if nargin < 13 || isempty(a_fin), a_fin = zeros(3,1); end
if nargin < 14 || isempty(a_fin_dot), a_fin_dot = zeros(3,1); end

%% Paso 1: errores de traslacion, ec. (16)
e_xi   = xi1 - ref.xi;                          % ec. (16)
eps_xi = xi2 - ref.dxi;                         % ec. (16)

%% Paso 2: control virtual nu
% SUPUESTO (el articulo no fija la ley): PD con prealimentacion,
%   nu = xi_dd_d - Kp e_xi - Kd eps_xi.
% Con Gamma = 0 (ec. 19) da eps_dot = nu - xi_dd_d = -Kp e - Kd eps en la
% direccion perpendicular a v_hat, que es la unica controlable.
nu = ref.ddxi - C.Kp*e_xi - C.Kd*eps_xi;

V = norm(v_rel);
sal.e_xi = e_xi; sal.eps_xi = eps_xi; sal.nu = nu; sal.V = V;

%% Guarda: sin velocidad relativa, v_hat no esta definido
if V < C.V_min
    n = R(:,1);                                 % sin orden: n = X_B actual
    sal.v_hat = n; sal.a_perp = zeros(3,1); sal.e_N = zeros(3,1);
    sal.alpha_td = 0; sal.alpha_td_sin_sat = 0; sal.guarda = 1;
    sal.ndot = zeros(3,1);
    if nargin >= 12, sal.ndot = R*cross(omega, [1;0;0]); end   % n = X_B => n_dot = R (omega x e1)
    return
end
v_hat = v_rel/V;                                % v_hat (ec. 21)

%% Opcion 'hibrida' (C.CN_modelo): pendiente distinta para prealimentacion y realimentacion
% En el vuelo nominal, el alpha lo sostiene el giro natural del cohete con
% las aletas en cero, y la fuerza normal es qbar C_Nalpha alpha. Para
% DESVIARSE de la referencia, las aletas de cola deben sostener el alpha
% adicional y su fuerza se opone a la sustentacion: pendiente efectiva
% C_Nalpha,ef = C_Nalpha (1 - l_cp/l_a). Por eso:
%   nu = nu_ff + nu_fb,  nu_ff = xi_dd_d,  nu_fb = -Kp e - Kd eps
%   a_ff = P (nu_ff - G),  a_fb = P nu_fb,  P = I - v v'   (G solo en la prealimentacion)
%   alpha_vec = m_T a_ff/(qbar C_Na) + m_T a_fb/(qbar C_Na,ef)
%   alpha_t,d = sat(||alpha_vec||), e_N = alpha_vec/||alpha_vec||, n como en la ec. (26).
% No se usa B_xi delta_bar: no hay lazo delta_bar -> alpha_t,d.
if strcmp(C.CN_modelo, 'hibrida')
    if nargin < 15 || isempty(CNa_ef), error('lazo_externo: falta CNa_ef para la opcion hibrida'); end
    Pv   = eye(3) - v_hat*v_hat.';
    nu_ff = ref.ddxi;  nu_fb = nu - nu_ff;
    % Realimentacion filtrada (C.tau_fb > 0): se usa nu_fb_bar (1er orden) y
    % su derivada exacta (nu_fb - nu_fb_bar)/tau_fb, que no contiene xi_ddot
    % ni, por tanto, la fuerza de aleta (ver config_control.m).
    usa_fbf = C.tau_fb > 0 && nargin >= 16 && ~isempty(nufb_f);
    if usa_fbf
        nufb_raw = nu_fb;                            % ley PD (lazo externo PD)
        % Con el CTA externo, la ley cruda que alimenta el filtro es la del
        % CTA (controlador.m).
        if nargin >= 18 && ~isempty(nufb_raw_in), nufb_raw = nufb_raw_in(:); end
        nu_fb    = nufb_f;
    end
    % Compensacion de la perturbacion estimada (observador, C.dhat_xi): la condicion
    % Gamma = 0 pasa a F_a = nu - G - D_xi_hat. Cancelar D_xi_hat exige una fuerza
    % normal adicional que sostienen las aletas, por lo que va en la parte de
    % correccion (pendiente C_Na,ef). Su derivada se desprecia (cuasi-estatica).
    dxi = zeros(3,1);
    if isfield(C, 'dhat_xi') && ~isempty(C.dhat_xi), dxi = C.dhat_xi(:); end
    a_ff = Pv*(nu_ff - G);
    a_fb = Pv*(nu_fb - dxi);
    if qbar*CNa_ef <= eps
        kff = Inf; kfb = Inf;
    else
        kff = m_T/(qbar*CNa);
        qfb = max(qbar, C.qbar_fb_min);          % programacion de k_fb con qbar (ver config_control.m)
        kfb = m_T/(qfb*CNa_ef);
    end
    avec = kff*a_ff + kfb*a_fb;                  % vector de inclinacion [rad]
    if any(~isfinite(avec)), avec = a_ff + a_fb; kff = Inf; end
    na = norm(avec);
    if na <= 1e-12 || ~isfinite(kff)
        if na <= 1e-12, e_N = zeros(3,1); alpha_td = 0; a_sin = 0;
        else, e_N = avec/na; alpha_td = C.alpha_max; a_sin = Inf; end
    else
        e_N = avec/na; a_sin = na; alpha_td = min(a_sin, C.alpha_max);
    end
    n = cos(alpha_td)*v_hat + sin(alpha_td)*e_N;    % ec. (26)
    sal.v_hat = v_hat; sal.a_perp = a_ff + a_fb; sal.e_N = e_N;
    sal.alpha_td = alpha_td; sal.alpha_td_sin_sat = a_sin; sal.guarda = 0;
    sal.ndot = [];
    if nargin < 11 || isempty(acc), return; end
    % Derivada analitica. En la fase balistica m_T y x_CG son constantes
    % (m_a = 0), asi que C_Na,ef es constante (su derivada por x_CG_dot es
    % nula). Tambien kff_dot/kff = kfb_dot/kfb = -qbar_dot/qbar = -2 V_dot/V.
    vr_dot = acc;                                    % v_w_dot ~ 0 (perturbacion)
    V_dot  = v_hat.'*vr_dot;
    vh_dot = (vr_dot - v_hat*V_dot)/V;
    Pd     = -(vh_dot*v_hat.' + v_hat*vh_dot.');     % d/dt P
    if usa_fbf
        nufb_dot = (nufb_raw - nufb_f)/C.tau_fb;
    else
        if nargin >= 17 && ~isempty(acc_fb), acf = acc_fb; else, acf = acc; end
        nufb_dot = -C.Kp*eps_xi - C.Kd*(acf - ref.ddxi);   % acc_fb: sin fuerza de aleta (C.fb_sin_aleta)
    end
    aff_dot = Pd*(nu_ff - G) + Pv*ref.dddxi;
    afb_dot = Pd*(nu_fb - dxi) + Pv*nufb_dot;
    if isfinite(kff)
        % kff_dot/kff = -2 V_dot/V; kfb igual solo si qbar > qbar_fb_min (si no, kfb es constante)
        av_dot = kff*aff_dot + kfb*afb_dot - kff*a_ff*(2*V_dot/V) ...
                 - (qbar > C.qbar_fb_min)*kfb*a_fb*(2*V_dot/V);
    else
        av_dot = zeros(3,1);
    end
    if na <= 1e-12
        ndot = vh_dot;
    else
        eN_dot = (av_dot - e_N*(e_N.'*av_dot))/na;
        if a_sin < C.alpha_max && isfinite(a_sin), al_dot = e_N.'*av_dot; else, al_dot = 0; end
        ca = cos(alpha_td); sa = sin(alpha_td);
        ndot = -sa*al_dot*v_hat + ca*vh_dot + ca*al_dot*e_N + sa*eN_dot;   % d/dt ec. (26)
    end
    sal.ndot = ndot;
    return
end

%% Paso 6: componente perpendicular a la velocidad, ec. (24)
% ec. (24): a_perp = (I - v v')(nu - G - B_xi delta_bar). Con la fuerza de
% aleta conocida dentro de Gamma (ec. 19), la condicion del paso 3 es
% F_a = nu - G - B_xi delta_bar (ec. 20); queda como perturbacion solo
% B_xi (delta - delta_bar).
a_perp = (eye(3) - v_hat*v_hat.')*(nu - G - a_fin);     % ec. (24)
na = norm(a_perp);

%% Paso 7: lado y magnitud de la inclinacion, ec. (25)
% CNa = C_Nalpha (ec. 25) en la opcion por defecto 'fuerza_aleta'. Las
% opciones de sensibilidad 'trim' y 'articulo_v1' se eligen en controlador.m.
if na <= C.tol_aperp
    e_N = zeros(3,1);                           % ec. (25): si ||a_perp|| = 0, alpha_t,d = 0
    alpha_td = 0; a_sin = 0;
else
    e_N = a_perp/na;                            % ec. (25)
    den = qbar*CNa;
    if den <= eps
        a_sin = Inf;                            % qbar -> 0: sin autoridad, se pide lo maximo
    else
        a_sin = m_T*na/den;                     % ec. (25), antes de saturar
    end
    alpha_td = min(a_sin, C.alpha_max);         % sat_{alpha_max}, ec. (25) (a_sin >= 0)
end

%% Paso 8: direccion deseada, ec. (26)
n = cos(alpha_td)*v_hat + sin(alpha_td)*e_N;    % ec. (26)

sal.v_hat = v_hat; sal.a_perp = a_perp; sal.e_N = e_N;
sal.alpha_td = alpha_td; sal.alpha_td_sin_sat = a_sin; sal.guarda = 0;

%% Derivada analitica de n (para w = R' n_dot, ec. 30)
% Se deriva la cadena de ecs. (24)-(26). La aceleracion que entra es la del
% modelo SIN la fuerza de aleta B_xi delta: el articulo trata esa fuerza
% como perturbacion (texto de ecs. 19 y 27). Si se incluyera, q_d_dot
% tendria un termino proporcional a delta_dot (Kd C_Ndelta/C_Nalpha ~ 2.8)
% y el lazo discreto delta -> q_d_dot -> delta tendria ganancia
% ~2.8/(b Ts) > 1 cerca del apogeo (lo que se observo con el diferenciador
% numerico de n). La derivada del viento (desconocida) tambien se trata como
% perturbacion: v_rel_dot = acc.
sal.ndot = [];
if nargin < 11 || isempty(acc), return; end
vr_dot = acc;                                        % d/dt(xi2 - v_w), con v_w_dot ~ 0
V_dot  = v_hat.'*vr_dot;
vh_dot = (vr_dot - v_hat*V_dot)/V;                   % d/dt(v_rel/V)
nu_dot = ref.dddxi - C.Kp*eps_xi - C.Kd*(acc - ref.ddxi);   % d/dt de la ley de nu
bvec   = nu - G - a_fin;
ap_dot = -(vh_dot*v_hat.' + v_hat*vh_dot.')*bvec + (eye(3) - v_hat*v_hat.')*(nu_dot - a_fin_dot);   % d/dt ec. (24)
if na <= C.tol_aperp
    ndot = vh_dot;                                   % n = v_hat
else
    eN_dot = (ap_dot - e_N*(e_N.'*ap_dot))/na;       % d/dt(a_perp/||a_perp||)
    if a_sin < C.alpha_max && isfinite(a_sin)
        % alpha_td = m_T ||a_perp||/(qbar C_Nalpha); m_T constante en la fase
        % balistica y qbar_dot/qbar = 2 V_dot/V (rho constante)
        al_dot = alpha_td*((e_N.'*ap_dot)/na - 2*V_dot/V);
    else
        al_dot = 0;                                  % saturado
    end
    ca = cos(alpha_td); sa = sin(alpha_td);
    ndot = -sa*al_dot*v_hat + ca*vh_dot + ca*al_dot*e_N + sa*eN_dot;   % d/dt ec. (26)
end
sal.ndot = ndot;
end
