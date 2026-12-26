function A = aerodinamica(xi2, R, omega, v_w, x_CG, P)
%AERODINAMICA  alpha, beta, qbar, fuerzas y momentos aerodinamicos.
%   A = aerodinamica(xi2, R, omega, v_w, x_CG, P)
%     xi2   3x1 velocidad del cohete en I (NED) [m/s]
%     R     3x3 rotacion B->I (ec. 10)
%     omega 3x1 [p;q;r] en B [rad/s]
%     v_w   3x1 viento en I (NED) [m/s]
%     x_CG  CG desde la nariz [m] (positivo hacia atras)
%
%   Salidas (fuerzas en N y momentos en N m, SIN dividir entre m_T ni J):
%     A.v_rel_I, A.v_rel_B, A.V, A.qbar, A.alpha, A.beta, A.alpha_t
%     A.a_ef, A.b_ef : "angulos" efectivos que multiplican a C_Nalpha
%                      (alpha y beta saturados en el modo lineal, o w/V y
%                      v/V en el modo de rango completo)
%     A.F_I      3x1 fuerza aerodinamica pasiva en I (arrastre + normal)
%     A.F_B_N    3x1 fuerza normal pasiva en B
%     A.F_I_D    3x1 arrastre en I
%     A.M_B      3x1 momentos pasivos [L;M;N] en B, SIN L_dist (ec. 16)
%     A.Fd_B     3x3 fuerza de aleta por unidad de delta, en B (columnas
%                    delta_a, delta_e, delta_r)
%     A.Md_B     3x3 momento de control por unidad de delta, en B (diagonal)
%
%   CONVENCIONES (FRD, x medido desde la nariz hacia atras):
%   v_rel_B = [u v w]'. alpha = atan2(w,u) > 0 si el aire llega por debajo
%   (nariz por encima de v_rel). beta = asin(v/V) > 0 si el aire llega por
%   la derecha (nariz a la izquierda de v_rel).
%   La fuerza normal empuja hacia el lado al que se inclina la nariz
%   respecto a v_rel (texto de ec. 6): alpha > 0 -> F_z < 0
%   (hacia arriba en B), y beta > 0 -> F_y < 0 (hacia la izquierda).

%% --- velocidad relativa y presion dinamica (texto de ecs. 4-5 y ec. 16)
v_rel_I = xi2 - v_w;                 % v_rel = xi2 - v_w (texto tras ec. 4); v_w = 0 da el modelo "con xi2" (ec. 5)
v_rel_B = R.'*v_rel_I;
u = v_rel_B(1); v = v_rel_B(2); w = v_rel_B(3);
V = norm(v_rel_I);
qbar = 0.5*P.rho_air*V^2*P.S;        % qbar = 1/2 rho V^2 S_ref  (incluye S_ref, ec. 16) [N]

%% --- angulos aerodinamicos (guarda: V >= P.V_min)
if V >= P.V_min
    alpha   = atan2(w, u);                  % ec. (5)
    beta    = asin(max(-1, min(1, v/V)));   % ec. (5)
    alpha_t = acos(max(-1, min(1, u/V)));   % ec. (28): cos(alpha_t) = cos(alpha) cos(beta)
else
    alpha = 0; beta = 0; alpha_t = 0;       % por debajo de V_min no se definen
end

if V >= P.V_min
    if P.aero_rango_completo
        % Opcion (NO es la del articulo): C_N = C_Nalpha*sin(alpha_t), con la
        % fuerza en el plano (v_rel, X_B). Sus componentes en B son w/V y v/V.
        % Para beta = 0, w/V = sin(alpha) exactamente. Es valido de 0 a 180 grados.
        a_ef = w/V;
        b_ef = v/V;
    else
        % Modelo del articulo: lineal en alpha y beta (ecs. 6 y 16),
        % con saturacion en P.ab_max (guarda numerica).
        a_ef = max(-P.ab_max, min(P.ab_max, alpha));
        b_ef = max(-P.ab_max, min(P.ab_max, beta));
    end
else
    a_ef = 0; b_ef = 0;
end

%% --- fuerzas pasivas (F_a de ec. 2 y ec. 6, multiplicadas por m_T)
% Arrastre: D = qbar*C_D a lo largo de -v_hat, como en ec. (6).
% ELECCION: se usa -v_hat (ejes de viento) y no -X_B. Asi el arrastre queda
% igual que en ec. (6) y que en los pasos 5 y 6 del lazo externo, que
% suponen D paralelo a v_hat. Ademas, C_D (OpenRocket) es un coeficiente
% en ejes de viento. Para evitar dividir entre V -> 0 se escribe
% -qbar*C_D*v_rel/V = -(1/2) rho S C_D V v_rel.
F_I_D = -0.5*P.rho_air*P.S*P.C_D*V*v_rel_I;          % ec. (6), termino -D v_hat

% Fuerza normal en B: -qbar C_Nalpha alpha en Z_B y -qbar C_Nalpha beta en Y_B.
% Coincide con ec. (6) del articulo actualizado (fuerza normal del cuerpo,
% perpendicular a X_B). Nota: la ec. (27) del lazo externo describe L e Y
% perpendiculares a v_hat; la diferencia es de O(alpha_t^2).
F_B_N = [0; -qbar*P.CN_alpha*b_ef; -qbar*P.CN_alpha*a_ef];
F_I   = F_I_D + R*F_B_N;

%% --- momentos pasivos, ec. (16) (sin L_dist, que entra en dinamica_cohete)
Vp = max(V, P.V_piso);                % guarda para los terminos d/(2V)
l_cp = P.x_cp - x_CG;                 % brazo CG -> CP (> 0 si CP detras del CG)
d = P.d;
% SUPUESTO: el cant fijo P.cant actua como un delta_a constante (ec. 16,
% termino qbar d C_l_delta_a delta_a). Con P.cant = 0 no tiene efecto.
L_B = qbar*d^2*P.Clp*omega(1)/(2*Vp) + qbar*d*P.Cld*P.cant;          % ec. (16)
M_B = -qbar*P.CN_alpha*a_ef*l_cp + qbar*d^2*P.Cmq*omega(2)/(2*Vp);   % ec. (16)
N_B =  qbar*P.CN_alpha*b_ef*l_cp + qbar*d^2*P.Cnr*omega(3)/(2*Vp);   % ec. (16)
M_Bv = [L_B; M_B; N_B];

%% --- control: fuerzas y momentos por unidad de delta
% Convencion: delta_e y delta_r son incrementos
% equivalentes de alpha y beta en las aletas. La fuerza de aleta va en las
% mismas direcciones que la fuerza normal pasiva:
%   F_z,aleta = -qbar C_Ndelta delta_e ,  F_y,aleta = -qbar C_Ndelta delta_r
% Aplicada en x_aleta (detras del CG, brazo l_a = x_aleta - x_CG > 0):
%   M = r x F, con r = [-l_a,0,0]:  M_y = l_a F_z = -qbar C_Nd l_a delta_e
%                                   N_z = -l_a F_y = +qbar C_Nd l_a delta_r
% Articulo actualizado (texto de ec. 16 y ec. 18): b_q = -b_r, con
% delta_e > 0 = borde de salida de las aletas horizontales hacia +Z_B (baja
% la nariz) y delta_r > 0 = borde de salida de las aletas verticales hacia
% +Y_B (nariz a la derecha). La fuerza de aleta es la de ec. (7).
l_a = P.x_alet - x_CG;
Fd_B = [0, 0,                  0;              % ec. (7) (multiplicada por m_T, en B)
        0, 0,                 -qbar*P.C_nd;
        0, -qbar*P.C_nd,       0];
Md_B = diag([ qbar*d*P.Cld, ...                 % ec. (16)/(18): b_p*J_x
             -qbar*P.C_nd*l_a, ...              % ec. (16)/(18): b_q*J_T = -b_r*J_T
              qbar*P.C_nd*l_a ]);               % ec. (16)/(18): b_r*J_T

A.v_rel_I = v_rel_I; A.v_rel_B = v_rel_B; A.V = V; A.qbar = qbar;
A.alpha = alpha; A.beta = beta; A.alpha_t = alpha_t;
A.a_ef = a_ef; A.b_ef = b_ef;
A.F_I = F_I; A.F_I_D = F_I_D; A.F_B_N = F_B_N;
A.M_B = M_Bv; A.Fd_B = Fd_B; A.Md_B = Md_B;
A.l_cp = l_cp; A.l_a = l_a;
end
