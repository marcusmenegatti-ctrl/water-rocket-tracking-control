function P = params_cohete()
%PARAMS_COHETE  Parametros del cohete de agua.
%   Valores confirmados contra OpenRocket salvo donde se indica.

%% ============ MASAS =====================================================
P.m_c      = 0.35;          % [kg]    carcasa seca (pesada del cohete real)
P.m_a0     = 0.50;          % [kg]    agua inicial
P.rho_agua = 1000;          % [kg/m3] densidad del agua

%% ============ GEOMETRIA (fisica) ========================================
P.d      = 0.11;            % [m]  diametro de referencia
P.r      = P.d/2;           % [m]  radio interno del deposito  (0.055)
P.S      = pi*P.r^2;        % [m2] area de referencia
P.L_tot  = 0.43;            % [m]  longitud total (nariz a tobera)
P.x_tob  = 0.43;            % [m]  estacion de la tobera desde la nariz
P.r_tob  = 0.0105;          % [m]  radio de garganta
P.A_tob  = pi*P.r_tob^2;    % [m2] area de garganta
P.x_cp   = 0.288;           % [m]  C.P. del cohete completo (OpenRocket)
P.x_alet = 0.374;           % [m]  C.P. de las aletas       (OpenRocket)
P.x_cg_c = 0.0702;          % [m]  C.G. de la carcasa seca (lastre en nariz)

%% ============ INERCIAS DE LA CARCASA SECA ===============================
P.Ix_c = 0.00032;           % [kg m2] rotacional
P.Iy_c = 0.0035;            % [kg m2] transversal

%% ============ PROPULSION (adiabatico + Bernoulli) =======================
P.V_bot = 0.002;            % [m3] volumen total de la botella
P.gamma = 1.4;              % exponente adiabatico (ver nota)
% P_atm de Torreon y P_0 = 100 psi MANOMETRICOS.
P.h_sitio = 1120;           % [m]  altitud de Torreon sobre el nivel del mar (coherente con rho_air = 1.10)
P.P_atm = 101325*(1 - 2.25577e-5*P.h_sitio)^5.25588;   % [Pa] atmosfera estandar a 1120 m = 88 573 Pa
P.P0    = 100*6894.76 + P.P_atm;   % [Pa] presion inicial ABSOLUTA = 100 psi manometricos + P_atm = 778 049 Pa
P.V0    = P.V_bot - P.m_a0/P.rho_agua;   % volumen inicial de aire
% NOTA: Thorncroft et al. midieron que un exponente politropico de 1.1
% ajusta mejor los datos experimentales que el 1.4 adiabatico seco.
% Vale la pena correr P.gamma = 1.1 como analisis de sensibilidad.

%% ============ AERODINAMICA ==============================================
P.CN_alpha = 6.62;          % [1/rad] pendiente de fuerza normal (Barrowman)
P.C_nd     = 4.70;          % [1/rad] fuerza normal por deflexion de aleta
P.CA       = 0.347;         % coef. de arrastre (OpenRocket, M < 0.1)
P.Cmq      = -72;           % amortiguamiento en cabeceo
P.Cnr      = -72;           % amortiguamiento en guinada
P.Clp      = -12.4;         % amortiguamiento en alabeo
% P.Cld (momento de alabeo por deflexion diferencial): se calcula al final
% con la geometria de las aletas (C_l_delta_a geometrico = 7.63).

%% ============ ENTORNO ===================================================
P.g       = 9.81;           % [m/s2]
P.rho_air = 1.10;           % [kg/m3] Torreon (~1120 m sobre el nivel del mar)

%% ============ ACTUADOR ==================================================
P.delta_max = deg2rad(17);  % [rad] saturacion de deflexion de aleta
P.cant      = deg2rad(0);   % [rad] cant fijo de las 4 aletas (0 = rectas)

%% ============ GUARDAS NUMERICAS =========================================
P.V_min  = 2.0;             % [m/s] umbral para calcular alpha y beta
P.V_piso = 1.0;             % [m/s] piso para los terminos d/(2V)
P.ab_max = deg2rad(20);     % [rad] saturacion de alpha y beta (modo lineal)
P.cf_min = 0.15;            % cota inferior de |cos(phi)| en la cinematica

%% ============ BANDERAS DE MODELO ========================================
P.aero_rango_completo = true;  % CN = CN_alpha*sin(alpha), valido 0-180 deg.
P.usa_jet_damping     = true;  % flujo de momento angular por la tobera
P.usa_dJ              = true;  % termino -dJ/dt * omega (inercia variable)
P.usa_fuerza_aleta    = true;  % fuerza directa de aleta (fase no minima)

%% ============ GEOMETRIA DE DIBUJO (solo visualizacion) ==================
G.L_total    = P.L_tot;
G.r_cuerpo   = P.r;
G.L_nariz    = 0.12;
G.n_aletas   = 4;
G.span       = 0.08;
G.cuerda_r   = 0.10;
G.cuerda_p   = 0.04;
G.flecha     = 0.06;
G.s_aleta_LE = P.L_tot - G.cuerda_r;
G.n_circ     = 24;
P.geo = G;

%% ============ C_l_delta_a GEOMETRICO ==================================
% Teoria de franjas con las 4 aletas en cruz: cada aleta aporta C_Nd/2 de fuerza
% normal y se deflecta +-delta_a, con brazo ybar = centroide de area de la aleta
% trapezoidal (envergadura b, cuerdas c_r y c_t) medido desde el eje del cohete:
%   ybar        = r + (b/3) (c_r + 2 c_t)/(c_r + c_t)     = 0.0893 m
%   C_l_delta_a = 2 C_Nd ybar/d                            = 7.63
% Coherente con el amortiguamiento de las mismas aletas, C_lp = -4 C_Nd (ybar/d)^2 = -12.39
% (tabla: -12.4).
P.ybar_aleta = P.r + (G.span/3)*(G.cuerda_r + 2*G.cuerda_p)/(G.cuerda_r + G.cuerda_p);   % [m]
P.Cld        = 2*P.C_nd*P.ybar_aleta/P.d;                                                % [1/rad]
end
