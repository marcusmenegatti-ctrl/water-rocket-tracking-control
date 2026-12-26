function C = config_control(variante, P)
%CONFIG_CONTROL  Ganancias y opciones del control en cascada (seccion III).
%   C = config_control(variante, P)
%     variante : 'PD', 'SMC' o 'CTA' (ley del lazo interno; el externo es PD)
%     P        : parametros de la planta, params_supuestos(params_cohete())
%
%   Todo lo que el articulo NO define esta marcado "SUPUESTO".
%   Unidades: ganancias del lazo interno en unidades de aceleracion angular
%   (rad/s^2), salvo C.smc.k_delta, que esta en rad de deflexion.

if nargin < 1 || isempty(variante), variante = 'PD'; end
C.variante = upper(variante);
if ~ismember(C.variante, {'PD', 'SMC', 'CTA'})
    error('config_control: variante "%s" no valida (PD, SMC o CTA)', variante);
end

%% ===== Muestreo e integracion ==========================================
% SUPUESTO: controlador en tiempo discreto a 1 kHz (tipico de un
% microcontrolador con IMU). La planta se integra con RK4 de paso fijo
% dt = Ts/n_sub, con retencion de orden cero de delta entre muestras.
% Los estados del controlador (diferenciador de Levant, integradores del
% CTA y de alabeo) se actualizan con Euler explicito al mismo Ts. Asi el
% sistema es un lazo muestreado consistente: ode45 de paso variable no
% maneja bien los terminos sign(.) de SMC/CTA/Levant (el paso colapsa).
C.Ts    = 1e-3;          % [s]  SUPUESTO
C.n_sub = 2;             % subpasos RK4 por muestra (dt = 0.5 ms; w_n*dt < 0.03)
C.t_max = 8;             % [s]  cota superior (termina al tocar el suelo)

%% ===== Lazo externo: nu = xi_dd_d - Kp e_xi - Kd eps_xi ==================
% SUPUESTO: PD con prealimentacion, isotropo y criticamente amortiguado,
% w_n = 2 rad/s. Justificacion: el vuelo balistico dura ~3.6 s, asi que
% w_n = 2 rad/s da un tiempo de asentamiento (2%) de ~2.9 s, dentro del
% vuelo. El lazo interno (w_n = 20 rad/s) es 10 veces mas rapido, como
% exige la separacion de escalas de la cascada. Solo la parte de nu
% perpendicular a v_hat tiene efecto (ec. 24); la componente a lo largo de
% v_hat se descarta sola.
C.wn_ext   = 2.0;                          % [rad/s]   SUPUESTO
C.zeta_ext = 1.0;                          %           SUPUESTO
C.Kp = C.wn_ext^2*eye(3);                  % [1/s^2]
C.Kd = 2*C.zeta_ext*C.wn_ext*eye(3);       % [1/s]

% SUPUESTO: alpha_max = 15 deg (< P.ab_max = 20 deg). Deja 5 deg de margen
% para el sobrepaso del lazo interno dentro de la region lineal.
C.alpha_max = deg2rad(15);                 % ec. (25)
% Fuerza lateral en alpha_t,d (C.CN_modelo):
%  'fuerza_aleta' : la fuerza de aleta conocida
%       B_xi_hat delta_bar entra en Gamma (ec. 19) y en
%       a_perp = (I - v v')(nu - G - B_xi_hat delta_bar) (ec. 24), con
%       alpha_t,d = sat(m_T ||a_perp||/(qbar C_Nalpha)) (ec. 25). delta_bar
%       es la deflexion aplicada filtrada (tau_acc) y B_xi_hat sale del
%       modelo interno con el x_CG y el qbar actuales. Solo queda como
%       perturbacion B_xi (delta - delta_bar). Con delta = 0 se reduce a la
%       version sin aletas (consistencia); en trimado equivale a C_Nalpha,ef.
%  'hibrida' (POR DEFECTO): nu = nu_ff + nu_fb (nu_ff = xi_dd_d, nu_fb = -Kp e - Kd eps);
%       alpha_vec = m_T P(nu_ff - G)/(qbar C_Na) + m_T P nu_fb/(qbar C_Na,ef),
%       con C_Na,ef = C_Na (1 - l_cp/l_a) y P = I - v v'. alpha_t,d =
%       sat(||alpha_vec||), e_N = alpha_vec/||alpha_vec||. En el vuelo nominal el
%       alpha lo sostiene el giro natural sin aletas (C_Na); para desviarse de
%       la referencia, las aletas de cola sostienen el alpha y se oponen a la
%       sustentacion (C_Na,ef). No usa B_xi delta_bar: no hay lazo delta_bar -> alpha_t,d.
%  'trim'        : C_Nalpha (1 - l_cp/l_a), sin fuerza de aleta (sensibilidad).
%  'articulo_v1' : C_Nalpha, sin fuerza de aleta (sensibilidad).
C.CN_modelo = 'hibrida';                   % POR DEFECTO (decision de los autores); ver opciones arriba
% Filtro de 1er orden de la realimentacion nu_fb (solo en 'hibrida').
% Motivo (diagnostico con series temporales, CTA sin viento): cerca del apogeo
% habia un ciclo limite de 10 Hz. alpha_t oscilaba entre 0.16 y 1.26 deg,
% delta_e hasta +-3.6 deg y la parte fb de alpha_vec llegaba a 0.6 deg con
% ||e_xi|| < 1 mm. Camino: delta -> fuerza de aleta -> eps -> Kd eps ->
% k_fb = m_T/(qbar C_Na,ef) -> alpha_t,d, y via nu_fb_dot = -Kd xi_ddot
% tambien -> q_d. La ganancia es Kd C_Nd/(C_Na,ef w) ~ 3.5 veces la de
% 'articulo_v1' y crece al bajar qbar. El filtro limita la realimentacion a la
% escala del lazo externo (w_n = 2 rad/s, retraso de ~6 deg con tau_fb = 0.05 s),
% y su derivada exacta (nu_fb - nu_fb_bar)/tau_fb ya no contiene xi_ddot: se
% corta la via directa delta -> q_d. SUPUESTO: tau_fb = 0.05 s.
% SOLO EN CTA. Aplicado por igual, desestabiliza PD y SMC con la
% incertidumbre de signos opuestos, con cualquier tau_fb entre 0.02 y 0.2 s
% (RMS lateral PD 0.29-0.52 m, SMC 1.0-4.8 m, con saturacion; sin filtro, 0.156 y
% 0.189 m). Sin filtro, nu_fb_dot = -Kp eps - Kd (xi_ddot - xi_d_ddot) aporta
% avance de fase al lazo externo, y PD y SMC lo necesitan. La oscilacion es
% propia de la ley fraccionaria del CTA (ganancia no lipschitziana cerca de
% 0); PD y SMC sin filtro ya cumplen (consistencia PD 0.041 deg).
% Alternativas probadas, que no cumplen: C.fb_sin_aleta = true (CTA 0.51 deg)
% y C.qbar_fb_min = 1.6/2.0/2.5 N (CTA 1.29/0.51/0.26 deg).
if strcmp(C.variante, 'CTA'), C.tau_fb = 0.05; else, C.tau_fb = 0; end   % [s] SUPUESTO
C.fb_sin_aleta = false;                    % nu_fb_dot con la aceleracion sin fuerza de aleta
C.qbar_fb_min = 0;                         % [N] qbar minimo en k_fb = m_T/(max(qbar, qbar_fb_min) C_Na,ef)
% C.dafin: incluir d(B_xi_hat delta_bar)/dt = B_xi_hat (delta - delta_bar)/tau_acc
% en la n_dot analitica. NO se usa: mete delta en q_d (lazo delta -> q_d ->
% delta con ganancia ~ k2 (C_Nd/C_Na)/(tau_acc b) ~ 0.8 en PD) y en la
% prueba satura delta (consistencia: 17 deg con tau = 0.05; 1.3 deg con
% tau = 0.1). Sin ese termino, B_xi_hat delta_bar se trata como cuasi-estatica en n_dot.
C.dafin = false;
% tau_acc (filtro de delta_bar, definido abajo) = 0.05 s. Barrido con
% 'fuerza_aleta' (PD, viento + incertidumbre): tau = 0.01/0.02/0.05/0.1/0.2 s
% -> RMS lateral 0.184/0.186/0.192/0.203/0.225 m. La consistencia en PD
% queda en 0.054-0.066 deg en todos los casos. En CTA, un tau mayor reduce la
% oscilacion en consistencia (0.05 s: 2.8 deg; 0.2 s: 1.1 deg), pero empeora
% el viento (0.118 -> 0.138 m).
C.V_min     = 3.0;       % [m/s] por debajo, v_hat no esta definido: n = X_B (sin orden)
C.tol_aperp = 1e-9;      % [m/s^2] ||a_perp|| menor que esto se toma como 0 (ec. 25)

%% ===== Lazo interno: proteccion de la division entre b =================
% SUPUESTO: si qbar < qbar_min (V < 5 m/s), b se evalua como si qbar =
% qbar_min. Asi el cociente queda acotado y la saturacion de delta hace el
% resto. En el vuelo nominal V >= 15 m/s, asi que nunca se activa.
C.V_bmin     = 5.0;                                   % [m/s] SUPUESTO
C.qbar_min   = 0.5*P.rho_air*C.V_bmin^2*P.S;          % [N]
C.delta_max  = P.delta_max;                           % 17 deg (planta)

%% ===== PD por canal: v = -k1 x1 - k2 x2 =================================
% Canal i = [alabeo; cabeceo; guinada], x1 = [sigma_p; e_q; e_r],
% x2 = [p; eps_q; eps_r]. sigma_p = int(p) dt (ver lazo_interno.m).
% SUPUESTO: w_n = 20 rad/s, zeta = 0.9 en los tres canales. Es 10 veces el
% lazo externo, y queda por debajo de la frecuencia natural aerodinamica de
% cabeceo (~38 rad/s a 26 m/s) y muy por debajo de la de Nyquist (pi/Ts).
wn_int = 20; z_int = 0.9;
C.pd.k1 = wn_int^2*ones(3,1);              % [1/s^2]
C.pd.k2 = 2*z_int*wn_int*ones(3,1);        % [1/s]

%% ===== SMC convencional: s = x2 + lambda x1 ==============================
% v = -lambda x2 - K sign(s), con K = k_delta |b| (rad/s^2).
% SUPUESTO: lambda = 15 1/s (polo de la superficie) y k_delta = 2 deg de
% deflexion para el termino discontinuo. Cota de la perturbacion igualada
% (en rad de deflexion) con 20% de error en C_Nalpha y alpha ~ 3 deg:
% 0.2*alpha*(C_Nalpha l_cp)/(C_Ndelta l_a) ~ 0.01 rad < 0.035 rad.
% phi = 0 -> sign puro (chattering visible); phi > 0 -> capa limite sat(s/phi).
C.smc.lambda  = 15*ones(3,1);              % [1/s]  SUPUESTO
C.smc.k_delta = deg2rad([1; 2; 2]);        % [rad]  SUPUESTO
C.smc.phi     = zeros(3,1);                % [rad/s] capa limite (0 = sign puro)

%% ===== CTA (Torres-Gonzalez et al., 2017) ================================
% u = -k1 |x1|^(1/3) sgn(x1) - k2 |x2|^(1/2) sgn(x2) + eta
% eta_dot = -k3 sgn(x1) - k4 sgn(x2)
% SUPUESTO: ganancias k1 = 25 L^(2/3), k2 = 15 L^(1/2), k3 = 2.3 L,
% k4 = 1.1 L (conjunto de ganancias reportado en el articulo de
% Torres-Gonzalez et al.), con
% L = cota de |d rho/dt| (rad/s^3) de la perturbacion igualada.
% SUPUESTO: L = [2; 10; 10] (alabeo; cabeceo; guinada). La estimacion
% conservadora (15% de error en el momento de veleta mas la rafaga) da
% ~30 rad/s^3 en cabeceo y guinada, pero las condiciones de ganancia del
% CTA son suficientes, no necesarias. En la prueba con viento e
% incertidumbre, L = 30 y L = 10 dan el mismo seguimiento (RMS lateral
% 0.252 vs 0.258 m), y L = 10 tiene 2.5 veces menos chattering (RMS de alta
% frecuencia 0.48 -> 0.20 deg). En alabeo la perturbacion (L_dist
% constante mas el error en C_lp p) casi no varia, y L = 2 baja el
% chattering de delta_a de 0.59 a 0.03 deg (la dinamica de alabeo es muy
% rapida: b_p ~ 340 rad/s^2/rad).
C.cta.L    = [2; 10; 10];                  % [rad/s^3] SUPUESTO
C.cta.kfac = [25, 15, 2.3, 1.1];           % SUPUESTO (ver arriba)
C.cta.k1 = C.cta.kfac(1)*C.cta.L.^(2/3);
C.cta.k2 = C.cta.kfac(2)*C.cta.L.^(1/2);
C.cta.k3 = C.cta.kfac(3)*C.cta.L;
C.cta.k4 = C.cta.kfac(4)*C.cta.L;
% SUPUESTO (antienrollamiento): |eta_i| <= |b_i| delta_max, es decir, el
% integrador no pide mas aceleracion de la que las aletas pueden dar.

%% ===== Derivadas de n: w (ec. 30), q_d_dot y r_d_dot ====================
% Se necesitan n_dot (para w = R' n_dot, ec. 30) y n_ddot (para
% w_dot = -omega x w + R' n_ddot, y de ahi q_d_dot y r_d_dot, derivando la
% ec. 32).
% modo = 'analitica' (POR DEFECTO): n_dot se obtiene derivando
%   analiticamente las ecs. (24)-(26) con la aceleracion del modelo SIN la
%   fuerza de aleta (tratada como perturbacion, como en el articulo) y
%   xi_d_dddot de la referencia. n_ddot se obtiene con un diferenciador de
%   Levant de 1er orden sobre n_dot (exacto si |n'''| <= L).
%   Justificacion: con 'levant2' (Levant de 2o orden sobre n, puramente
%   numerico), la fuerza directa de aleta B_xi delta entra en xi_ddot y, via
%   Kd eps en nu, n_ddot contiene Kd (C_Ndelta/C_Nalpha) delta_dot ~ 2.8
%   delta_dot. El lazo discreto delta -> q_d_dot -> delta tiene entonces
%   ganancia ~2.8/(b Ts) > 1 cerca del apogeo: ruido de 0.1 deg (PD) y un
%   ciclo limite de ~1 deg (CTA), que desaparecen con usa_fuerza_aleta =
%   false. Con 'analitica' esa ganancia baja a
%   ~2.8/b << 1.
C.lev.modo = 'analitica';
C.lev.lam1 = [1.5, 1.1];                   % Levant 1er orden (Levant 2003)
% Aceleracion xi_ddot usada en la n_dot analitica (C.acc_modo):
%  'modelo' : ec. (2) del modelo interno SIN B_xi delta: la fuerza de
%             aleta es perturbacion, tal cual el articulo. Con viento, la
%             fuerza de TRIMADO (persistente) deja un sesgo en w de ~3 deg/s
%             en eps_q: e_q ~ -0.2 deg en SMC y un ciclo limite de ~20 Hz en CTA.
%  'delta_f' (POR DEFECTO): 'modelo' + B_xi_hat * delta_f, con delta_f la
%             deflexion aplicada filtrada (1er orden, tau_acc). Capta el
%             trimado sin reintroducir el lazo delta_dot -> q_d_dot:
%             ganancia ~ Kd (C_Nd/C_Na)/(tau_acc b) ~ 2.8/(0.05*600) ~ 0.1 < 1.
%  'medida' : 'modelo' + LPF(a_medida - a_modelo) (acelerometro). Funciona
%             con el modelo exacto, pero con 15% de error en C_Nalpha mete
%             alpha -> fuerza normal en n_dot con 50 ms de retraso, y el lazo
%             externo se degrada mucho (RMS lateral 0.36 -> 2.6 m en PD).
% Resultados de la comparacion (viento + incertidumbre, RMS lateral PD/CTA):
% modelo 0.40/0.25 m, delta_f 0.36/0.25 m, medida 2.55/1.09 m.
% SUPUESTO: tau_acc = 50 ms (el trimado cambia en escalas de 0.1-0.5 s).
C.tau_acc = 0.05;                          % [s] SUPUESTO
C.acc_modo = 'delta_f';                    % 'modelo' | 'delta_f' | 'medida'
% Diferenciador de Levant (n_ddot a partir de n_dot, o n_dot y n_ddot a
% partir de n en el modo 'levant2'). L es la cota de |n'''| en ambos casos.
% SUPUESTO: L = 300 1/s^3. Justificacion: en el vuelo nominal, justo al
% apagarse el motor, hay una oscilacion de veleta en cabeceo (~38 rad/s,
% |q| ~ 0.2 rad/s) con |n'''| = 222 1/s^3 (medido con n = X_B nominal).
% Con L = 100 el diferenciador pierde la exactitud en ese transitorio
% (error de q_d_dot ~ 2 rad/s^2). Con L >= 1000 domina el ruido de
% discretizacion, ~ L Ts en n_ddot (probado: L = 100/300/1000/3000).
% lambda = [3, 1.5, 1.1] (Levant 2003).
C.lev.L   = 300;                           % [1/s^3] SUPUESTO
C.lev.lam = [3, 1.5, 1.1];

%% ===== Servo =============================================================
% Si tau_servo > 0, delta aplicada sigue a la ordenada con 1er orden.
% SUPUESTO: por defecto no hay dinamica de servo (tau = 0).
C.tau_servo = 0;                           % [s]

%% ===== Informacion disponible para el controlador =======================
% SUPUESTO: el controlador mide el estado completo y los datos de aire
% (V, alpha, beta -> v_rel), como supone el articulo al usar v_rel en
% v_hat (ec. 21) y alpha, beta en f_omega (ec. 12).
% Con mide_viento = false, el controlador usa v_rel = xi2 (sin viento).
C.mide_viento = true;
% Estimador de viento opcional, activo solo con mide_viento = false (ver
% controlador.m). SUPUESTO: tau_w = 0.2 s. Desactivado por defecto.
C.est_viento = false;
C.tau_w = 0.2;                             % [s] SUPUESTO
% Modelo interno del controlador: factores multiplicativos sobre P para
% f_omega_hat, B_omega_hat, C_Nalpha_hat (incertidumbre parametrica).
% struct() vacio = modelo exacto.
C.factores = struct();

%% ===== Orden de apuntado fija (solo para la prueba de signos) ===========
C.n_fijo = [];                             % 3x1 en I; si no esta vacio, se omite el lazo externo
end
