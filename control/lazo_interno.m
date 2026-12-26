function [delta, dxc, sal] = lazo_interno(n, ndot, nddot, x, f_om, b_om, xc, delta_prev, qbar, C)
%LAZO_INTERNO  Apuntado en el marco cuerpo y leyes por canal (seccion III-B).
%   [delta, dxc, sal] = lazo_interno(n, ndot, nddot, x, f_om, b_om, xc, delta_prev, qbar, C)
%     n, ndot, nddot : direccion deseada en I y sus derivadas (diferenciador)
%     x              : estado de la planta (13x1)
%     f_om (3x1), b_om (3x1) : f_omega y diag(B_omega) del modelo del
%                      controlador (aux de dinamica_cohete, ecs. 4 y 13).
%     xc             : estado del controlador (xc.sigma_p, xc.eta)
%     delta_prev     : deflexion aplicada en la muestra anterior (para p_dot)
%     qbar           : presion dinamica del modelo (para proteger 1/b)
%     C              : config_control(...)
%   Salidas:
%     delta : [delta_a; delta_e; delta_r] ya saturada a +-delta_max
%     dxc   : derivadas de los estados del controlador (sigma_p, eta)
%     sal   : magnitudes intermedias (errores, tasas deseadas, etc.)

eta1  = x(7:9);
omega = x(10:12);
p = omega(1); q = omega(2); r = omega(3);
R = rotacion_312(eta1);                          % ec. (5)

%% Paso 9: direccion deseada vista desde el cuerpo, ec. (28)
nB = R.'*n;                                      % ec. (28)
n1 = nB(1);

%% Paso 10: errores de apuntado, ec. (29)
e_q =  nB(3);                                    % ec. (29)
e_r = -nB(2);                                    % ec. (29)

%% Paso 11: movimiento propio de n visto desde el cuerpo, ec. (30)
w    = R.'*ndot;                                 % w := R' n_dot, ec. (30)
wdot = -cross(omega, w) + R.'*nddot;             % d/dt(R' n_dot) con dR'/dt = -[w]x R'

%% Paso 13: tasas deseadas, ec. (32)
q_d = -p*e_r - w(3);                             % ec. (32)
r_d =  p*e_q + w(2);                             % ec. (32)

%% Paso 14: errores de tasa (texto de ecs. 33-35)
eps_q = q - q_d;
eps_r = r - r_d;

%% Derivadas de las tasas deseadas (necesarias en ecs. 34-35)
% Derivando ec. (32) y usando la cinematica exacta ec. (31):
e_q_dot = n1*q + p*e_r + w(3);                   % ec. (31)
e_r_dot = n1*r - p*e_q - w(2);                   % ec. (31)
% SUPUESTO: p_dot se estima con el modelo y la deflexion de la muestra
% anterior (p_dot = f_p + b_p delta_a(k-1)), para no cerrar un lazo
% algebraico. El articulo trata este acoplamiento como perturbacion.
p_dot  = f_om(1) + b_om(1)*delta_prev(1);
qd_dot = -p_dot*e_r - p*e_r_dot - wdot(3);
rd_dot =  p_dot*e_q + p*e_q_dot + wdot(2);

%% Signo de b
% Ec. (13): b_q = -b_r, con b_r = qbar C_Ndelta (x_aleta - x_CG)/J_T > 0
% (delta_e > 0 baja la nariz; delta_r > 0 lleva la nariz a la derecha).
% Se usa b = diag(aux.B_omega) de la planta. La prueba de signos
% (prueba_signos.m) confirma que e_q < 0 produce q_dot > 0 (delta_e < 0)
% y e_r < 0 produce r_dot > 0 (delta_r > 0), como pide el texto de la
% ec. (29).

%% Proteccion de la division entre b (qbar pequeno)
% b es proporcional a qbar. Si qbar < qbar_min se usa el b que tendria con
% qbar_min (misma direccion). Asi 1/b queda acotado y la saturacion de
% delta hace el resto.
% Si qbar ~ 0 (o b = 0), las aletas no tienen autoridad: delta = 0 en ese canal.
b = b_om(:);
sin_autoridad = (qbar <= 1e-9) | (abs(b) <= 1e-12);
if qbar < C.qbar_min && qbar > 1e-9
    b = b*(C.qbar_min/qbar);
end
b(sin_autoridad) = 1;                            % valor inocuo; delta se anula abajo

%% Estados de los canales (dobles integradores)
% Alabeo, ec. (33): eps_p = p y eps_p_dot = f_p + b_p delta_a. SUPUESTO:
% se agrega sigma_p = int(p) dt como primer estado, para que los tres
% canales tengan grado relativo 2 y usen la misma ley (PD, SMC o CTA).
% sigma_p -> 0 implica p -> 0 (objetivo del articulo: solo p -> 0).
% Cabeceo, ec. (34): e_q_dot = eps_q, eps_q_dot = f_q + b_q delta_e - q_d_dot.
% Guinada, ec. (35): e_r_dot = eps_r, eps_r_dot = f_r + b_r delta_r - r_d_dot.
x1 = [xc.sigma_p; e_q; e_r];
x2 = [p; eps_q; eps_r];
% Parte conocida (equivalente): acel. que anula la deriva nominal de x2
acc_nom = [0; qd_dot; rd_dot] - f_om(:);
% Rechazo de la perturbacion estimada por el observador (C.dhat_om = D_omega_hat
% en B): se cancela junto con f_omega en la ec. (39).
if isfield(C, 'dhat_om') && ~isempty(C.dhat_om), acc_nom = acc_nom - C.dhat_om(:); end

%% Leyes por canal: x2_dot = b delta - acc_nom = v  =>  delta = (acc_nom + v)/b
eta_dot = zeros(3,1);
switch C.variante
    case 'PD'
        v = -C.pd.k1.*x1 - C.pd.k2.*x2;
        s = x2;
    case 'SMC'
        % SMC convencional (Utkin 1992; Slotine y Li 1991):
        % s = x2 + lambda x1, v = -lambda x2 - K sgn(s), K = k_delta |b|
        s = x2 + C.smc.lambda.*x1;
        K = C.smc.k_delta.*abs(b);
        sg = sign(s);
        capa = C.smc.phi > 0;
        sg(capa) = max(-1, min(1, s(capa)./C.smc.phi(capa)));
        v = -C.smc.lambda.*x2 - K.*sg;
    case 'CTA'
        % Continuous Twisting Algorithm (Torres-Gonzalez et al., 2017):
        % u = -k1 [x1]^(1/3) - k2 [x2]^(1/2) + eta,  eta_dot = -k3 [x1]^0 - k4 [x2]^0
        sgnp = @(y, a) abs(y).^a.*sign(y);
        v = -C.cta.k1.*sgnp(x1, 1/3) - C.cta.k2.*sgnp(x2, 1/2) + xc.eta;
        % Terminos lineales opcionales (C.cta.k1l, C.cta.k2l; por defecto 0). SUPUESTO:
        % dominan con errores grandes (como un PD) y el CTA cerca de cero.
        if isfield(C.cta, 'k1l'), v = v - C.cta.k1l.*x1; end
        if isfield(C.cta, 'k2l'), v = v - C.cta.k2l.*x2; end
        eta_dot = -C.cta.k3.*sign(x1) - C.cta.k4.*sign(x2);
        s = x2;
end

delta_cmd = (acc_nom + v)./b;                    % ecs. (33)-(35) despejadas
delta_cmd(sin_autoridad) = 0;
eta_dot(sin_autoridad)   = 0;
delta = max(-C.delta_max, min(C.delta_max, delta_cmd));   % saturacion del servo

dxc.sigma_p = p;
dxc.eta     = eta_dot;
dxc.eta_max = abs(b)*C.delta_max;                % antienrollamiento del CTA (SUPUESTO)

sal.nB = nB; sal.e_q = e_q; sal.e_r = e_r; sal.q_d = q_d; sal.r_d = r_d;
sal.eps_q = eps_q; sal.eps_r = eps_r; sal.w = w; sal.qd_dot = qd_dot; sal.rd_dot = rd_dot;
sal.delta_cmd = delta_cmd; sal.s = s; sal.b = b; sal.v = v;
end
