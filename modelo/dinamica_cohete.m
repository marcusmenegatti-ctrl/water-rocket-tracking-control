function [dx, aux] = dinamica_cohete(t, x, delta, p, pert)
%DINAMICA_COHETE  Planta 6-DOF del cohete de agua (seccion II del articulo,
%   ecs. 1-19; la numeracion corresponde a la version del articulo con la
%   reformulacion del viento, ecs. 5-9).
%   [dx, aux] = dinamica_cohete(t, x, delta, p, pert)
%
%   Estado (13x1):  x = [xi1(3); xi2(3); eta1(3); omega(3); m_a]
%     xi1   posicion del CG en I (NED) [m]
%     xi2   velocidad en I (NED) [m/s]
%     eta1  [phi; theta; psi], Euler 3-1-2 (B -> I) [rad]
%     omega [p; q; r] en B (FRD) [rad/s]
%     m_a   masa de agua [kg] (en el articulo es un parametro conocido
%           que varia en el tiempo; aqui se integra como estado 13)
%   delta = [delta_a; delta_e; delta_r] deflexiones virtuales [rad]
%           (la planta satura cada una en +-p.delta_max si p.satura_delta)
%   p     struct de params_supuestos(params_cohete()): la planta REAL
%   pert  struct (opcional, puede ser [] o struct()), campos opcionales:
%     v_w      3x1 viento en I (NED) [m/s]
%     D_xi     3x1 perturbacion externa de aceleracion en I [m/s^2] (ec. 2)
%     D_omega  3x1 perturbacion externa de acel. angular en B [rad/s^2] (ec. 4)
%     L_dist   escalar, momento de alabeo de perturbacion [N m] (ec. 16)
%     P_modelo struct de parametros NOMINALES (opcional) para la
%              descomposicion de la ec. (8). Por defecto, P_modelo = p
%              (modelo exacto). Solo afecta a aux, nunca a dx.
%     descomponer  logico (opcional, true por defecto). false omite los
%              campos de la ec. (8) en aux (cuesta ~4 veces menos).
%   Cada campo v_w, D_xi, D_omega y L_dist puede ser numerico o un handle
%   @(t,x).
%
%   dx: derivada REAL del estado (13x1). Usa las fuerzas con la velocidad
%   relativa al aire xi2 - v_w, los parametros p y las perturbaciones
%   externas. Es decir: ec. (2) con D_xi de ec. (8), etc.
%
%   aux: magnitudes intermedias. Los campos que
%   existian antes (f_omega, B_omega, B_xi, F_a, T_m, ...) siguen evaluados
%   con p y con el viento de pert, como antes. Los campos nuevos de la
%   descomposicion de las ecs. (8)-(9) se calculan solo si se pide aux:
%     aux.F_nom  (12x1) = [xi2; g_xi T_m + F_a + G; Winv*omega; f_omega]
%     aux.Gu_nom (12x3) = [0; B_xi; 0; B_omega]
%     aux.E      (12x6) matriz E constante de ec. (9)
%     aux.d_true (6x1)  = [D_xi; D_omega] verdadera, ec. (8)
%     aux.d_viento, aux.d_modelo, aux.d_ext, aux.d_riel (6x1): sus partes
%   F_nom, Gu_nom se evaluan con P_modelo y SIN viento (con xi2). Se cumple
%   dx(1:12) = F_nom + Gu_nom*aux.delta + E*d_true (redondeo).

if nargin < 5 || isempty(pert), pert = struct(); end
if nargin < 3 || isempty(delta), delta = zeros(3,1); end
delta = delta(:);

%% --- desempaquetar estado
xi1   = x(1:3);
xi2   = x(4:6);
eta1  = x(7:9);
omega = x(10:12);
m_a   = max(x(13), 0);          % guarda: ode45 puede pasar ligeramente de 0

%% --- perturbaciones
v_w     = leer(pert, 'v_w',     zeros(3,1), t, x);
D_xi    = leer(pert, 'D_xi',    zeros(3,1), t, x);
D_omega = leer(pert, 'D_omega', zeros(3,1), t, x);
L_dist  = leer(pert, 'L_dist',  0,          t, x);

%% --- actuador
delta_cmd = delta;
if p.satura_delta
    delta = max(-p.delta_max, min(p.delta_max, delta));
end

%% --- cinematica de orientacion
R     = rotacion_312(eta1);                      % ec. (10)
Wi    = Winv_312(eta1, p.cf_min);                % ec. (12)

%% --- terminos REALES (parametros p, velocidad relativa xi2 - v_w)
Tr = terminos(xi2, R, omega, m_a, v_w, p);
L_term = [L_dist/Tr.Jx; 0; 0];                   % L_dist dentro de f_p, ec. (17)

dxi1   = xi2;                                                        % ec. (1)
dxi2   = Tr.gT + Tr.F_a + Tr.B_xi*delta + Tr.G + D_xi;               % ec. (2) con F_a^w, B_xi^w
deta1  = Wi*omega;                                                   % ecs. (3), (12)
domega = Tr.f_omega + L_term + Tr.B_omega*delta + D_omega;           % ec. (4) con f_omega^w, B_omega^w
dm_a   = Tr.E.mdot_a;                                                % texto ec. (19)
dxi2_libre = dxi2; domega_libre = domega;

%% --- restriccion de riel (no esta en el articulo)
% Mientras el cohete recorre el riel, solo se mueve a lo largo de su eje
% u = g_xi(eta1_lanz). La reaccion normal del riel (sin friccion) anula las
% componentes transversales. La orientacion queda fija (deta1 = 0 y
% domega = 0). Se considera "en el riel" si 0 <= s < L_riel y el
% desplazamiento lateral respecto al eje es menor que tol_riel.
en_riel = false;
if p.usa_riel
    u_r = direccion_riel(p);
    dxr = xi1 - p.pos_lanz;
    s   = u_r.'*dxr;
    lat = norm(dxr - s*u_r);
    if s < p.L_riel && lat < p.tol_riel
        en_riel = true;
        a_par = u_r.'*dxi2;
        if s <= 0 && a_par < 0 && u_r.'*xi2 <= 0
            a_par = 0;                        % apoyado en la base del riel
        end
        dxi1   = u_r*(u_r.'*xi2);
        dxi2   = u_r*a_par;
        deta1  = zeros(3,1);
        domega = zeros(3,1);
    end
end

dx = [dxi1; dxi2; deta1; domega; dm_a];

if nargout > 1
    E = Tr.E; MI = Tr.MI; A = Tr.A;
    aux.t = t;
    aux.R = R; aux.g_xi = R(:,1);
    aux.T = E.T; aux.T_m = Tr.T_m; aux.v_e = E.v_e; aux.mdot_a = E.mdot_a;
    aux.P_aire = E.P_aire;
    aux.m_T = MI.m_T; aux.x_CG = MI.x_CG; aux.J = MI.J; aux.Jx = MI.Jx; aux.JT = MI.JT;
    aux.kappa = MI.kappa; aux.l_e = MI.l_e;
    aux.V = A.V; aux.qbar = A.qbar; aux.alpha = A.alpha; aux.beta = A.beta;
    aux.alpha_t = A.alpha_t; aux.v_rel_I = A.v_rel_I; aux.v_rel_B = A.v_rel_B;
    aux.F_a = Tr.F_a; aux.B_xi = Tr.B_xi; aux.G = Tr.G;
    aux.M_B = A.M_B + [L_dist;0;0];
    aux.f_omega = Tr.f_omega + L_term; aux.B_omega = Tr.B_omega;
    aux.delta_cmd = delta_cmd; aux.delta = delta;
    aux.en_riel = en_riel;
    aux.margen_estatico = (p.x_cp - MI.x_CG)/p.d;   % [calibres]

    %% --- descomposicion de las ecs. (8)-(9)  (se omite con pert.descomponer = false)
    if isstruct(pert) && isfield(pert, 'descomponer') && isequal(pert.descomponer, false), return; end
    if isstruct(pert) && isfield(pert, 'P_modelo') && ~isempty(pert.P_modelo)
        Pm = pert.P_modelo;
    else
        Pm = p;
    end
    N0 = terminos(xi2, R, omega, m_a, zeros(3,1), Pm);   % modelo nominal, sin viento (con xi2)
    Nw = terminos(xi2, R, omega, m_a, v_w,        Pm);   % modelo nominal, con viento (superindice w)

    % ec. (9): F(x) y G_u(x) con el modelo nominal sin viento
    aux.F_nom  = [xi2; N0.gT + N0.F_a + N0.G; Wi*omega; N0.f_omega];
    aux.Gu_nom = [zeros(3); N0.B_xi; zeros(3); N0.B_omega];
    aux.E      = [zeros(3) zeros(3); eye(3) zeros(3); zeros(3) zeros(3); zeros(3) eye(3)];

    % ec. (8), parte del viento: [F_a^w - F_a] + [B_xi^w - B_xi] delta, idem en omega
    d_viento = [ (Nw.F_a - N0.F_a) + (Nw.B_xi - N0.B_xi)*delta;
                 (Nw.f_omega - N0.f_omega) + (Nw.B_omega - N0.B_omega)*delta ];
    % Delta (ec. 8): (a) error de modelo = planta real - modelo nominal, ambos con viento
    d_modelo = [ (Tr.gT + Tr.F_a + Tr.B_xi*delta + Tr.G) - (Nw.gT + Nw.F_a + Nw.B_xi*delta + Nw.G);
                 (Tr.f_omega + Tr.B_omega*delta) - (Nw.f_omega + Nw.B_omega*delta) ];
    % (b) perturbaciones externas
    d_ext  = [D_xi; D_omega + L_term];
    % (c) reaccion del riel (fuera del riel es cero)
    d_riel = [dxi2 - dxi2_libre; domega - domega_libre];

    aux.d_viento = d_viento; aux.d_modelo = d_modelo; aux.d_ext = d_ext; aux.d_riel = d_riel;
    aux.d_true   = d_viento + d_modelo + d_ext + d_riel;      % [D_xi; D_omega], ec. (8)
    aux.P_modelo_usado = ~isequal(Pm, p);
end
end

%% ------------------------------------------------------------------------
function Tm = terminos(xi2, R, omega, m_a, v_w, P)
%TERMINOS  g_xi T_m, F_a, B_xi, G, f_omega (sin L_dist) y B_omega con los
%   parametros P y el viento v_w (v_w = 0 -> evaluacion "con xi2", ec. 5).
pp = omega(1); qq = omega(2); rr = omega(3);
E  = empuje(m_a, P);                              % ec. (19)
MI = masa_inercia(m_a, E.mdot_a, P);              % ecs. (13)-(14) + SUPUESTOS
A  = aerodinamica(xi2, R, omega, v_w, MI.x_CG, P);% ecs. (5), (6), (16)
m_T = MI.m_T;
Tm.T_m = E.T/m_T;                                 % T_m = T/m_T (texto ec. 2)
Tm.gT  = R(:,1)*Tm.T_m;                           % g_xi T_m (ec. 2)
Tm.F_a = A.F_I/m_T;                               % ec. (6), dividida entre m_T
if P.usa_fuerza_aleta
    Tm.B_xi = R*A.Fd_B/m_T;                       % ec. (7)
else
    Tm.B_xi = zeros(3);
end
Tm.G = [0; 0; P.g];                               % G (texto ec. 2), NED
Jx = MI.Jx; JT = MI.JT; kT = MI.kappa_T; kx = MI.kappa_x;
Tm.f_omega = [ (A.M_B(1) - kx*pp)/Jx;                          % ec. (17) (kappa_x = 0, ec. 13)
               (A.M_B(2) - pp*rr*(Jx - JT) - kT*qq)/JT;        % ec. (17), giroscopico ec. (15)
               (A.M_B(3) - pp*qq*(JT - Jx) - kT*rr)/JT ];      % ec. (17)
Tm.B_omega = diag(diag(A.Md_B)./[Jx; JT; JT]);                 % ec. (18): b_q = -b_r
Tm.Jx = Jx; Tm.E = E; Tm.MI = MI; Tm.A = A;
end

function v = leer(s, campo, defecto, t, x)
if isstruct(s) && isfield(s, campo) && ~isempty(s.(campo))
    v = s.(campo);
    if isa(v, 'function_handle'), v = v(t, x); end
    if ~isscalar(defecto), v = v(:); end
else
    v = defecto;
end
end
