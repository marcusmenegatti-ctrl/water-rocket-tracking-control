function MI = masa_inercia(m_a, mdot_a, P)
%MASA_INERCIA  Masa, CG, inercias, sus derivadas y kappa (ecs. 13-14).
%   MI = masa_inercia(m_a, mdot_a, P)
%     MI.m_T      [kg]      masa total m_c + m_a                  (texto ec. 2)
%     MI.x_CG     [m]       CG desde la nariz, positivo hacia atras
%     MI.Jx, MI.JT [kg m2]  inercias longitudinal y transversal  (ec. 13)
%     MI.J        3x3       diag(Jx, JT, JT)                      (ec. 13)
%     MI.dJx_dm, MI.dJT_dm, MI.dxCG_dm   derivadas analiticas respecto a m_a
%     MI.Jx_dot, MI.JT_dot  [kg m2/s]   = dJ/dm_a * mdot_a
%     MI.l_e      [m]       distancia tobera-CG = P.x_tob - x_CG
%     MI.kappa_x, MI.kappa_T, MI.kappa (3x3)                      (ec. 14)
%
%   SUPUESTO (modelo del agua, el articulo no lo da):
%     - El agua es un cilindro macizo de radio P.r pegado a la tobera
%       (la aceleracion del empuje la mantiene al fondo). Tiene altura
%       h = m_a/(rho_f*pi*r^2) y su CG esta en x_w = P.x_tob - h/2.
%     - Se desprecia el cuello y el hombro de la botella: el cilindro llega
%       hasta la estacion de la tobera.
%     - Inercia propia del agua en cabeceo/guinada:
%       JT_w = m_a (3 r^2 + h^2)/12 (cilindro macizo).
%   DECISION DE LOS AUTORES (agua irrotacional en alabeo): el agua NO gira con
%   la botella alrededor de X_B. Por eso no aporta a J_x ni a Jdot_x, y
%   kappa_x no lleva el termino de chorro del agua: J_x = P.Ix_c constante
%   y kappa_x = 0. El agua sigue aportando a m_T, x_CG, J_T, Jdot_T y kappa_T.
%     - Carcasa: P.m_c, P.x_cg_c, P.Ix_c, P.Iy_c (datos de los autores).
%     - Ejes paralelos respecto al CG total.
%   En kappa (ec. 14): l_e = P.x_tob - x_CG y r_t = P.r_tob.
%   Banderas: P.usa_dJ (terminos Jdot) y P.usa_jet_damping (terminos -mdot*(.)).

m_a  = max(m_a, 0);
r    = P.r;
rhof = P.rho_agua;
c_h  = 1/(rhof*pi*r^2);            % dh/dm_a

% --- geometria del agua (SUPUESTO)
h    = m_a*c_h;
x_w  = P.x_tob - h/2;
dh   = c_h;
dx_w = -c_h/2;

% --- masa total (texto ec. 2)
m_T = P.m_c + m_a;

% --- CG total
x_CG    = (P.m_c*P.x_cg_c + m_a*x_w)/m_T;
dxCG_dm = (x_w + m_a*dx_w - x_CG)/m_T;       % derivada de (m_c x_c + m_a x_w)/(m_c+m_a)

% --- inercias (SUPUESTO: ejes paralelos, cilindro de agua)
JT_w0 = m_a*(3*r^2 + h^2)/12;               % inercia propia del agua respecto a su CG
dc    = P.x_cg_c - x_CG;                    % brazo carcasa
dw    = x_w - x_CG;                         % brazo agua

Jx = P.Ix_c;                                % decision de los autores: agua irrotacional en alabeo
JT = P.Iy_c + P.m_c*dc^2 + JT_w0 + m_a*dw^2;

% derivadas analiticas respecto a m_a
dJx_dm = 0;                                 % decision de los autores: agua irrotacional en alabeo
dJT_dm = -2*P.m_c*dc*dxCG_dm ...
         + (3*r^2 + h^2)/12 + m_a*(2*h*dh)/12 ...
         + dw^2 + 2*m_a*dw*(dx_w - dxCG_dm);

Jx_dot = dJx_dm*mdot_a;
JT_dot = dJT_dm*mdot_a;

l_e = P.x_tob - x_CG;

% --- kappa, ec. (14)
% DECISION DE LOS AUTORES (agua irrotacional en alabeo): kappa_x = 0. Como el
% agua no gira con la botella, Jdot_x = 0 y el chorro no saca momento
% angular de alabeo (se elimina -mdot_a r_t^2/2 de ec. 14). Con el agua
% girando como solido, kappa_x = mdot_a (r^2 - r_t^2)/2 < 0 antiamortiguaba
% el alabeo.
kx = 0; kT = 0;
if P.usa_dJ
    kT = kT + JT_dot;                       % termino Jdot_T, ec. (14)
end
if P.usa_jet_damping
    kT = kT - mdot_a*l_e^2;                 % -mdot_a l_e^2, ec. (14)
end

MI.m_T = m_T; MI.x_CG = x_CG; MI.h_agua = h; MI.x_agua = x_w;
MI.Jx = Jx; MI.JT = JT; MI.J = diag([Jx JT JT]);   % ec. (13)
MI.dJx_dm = dJx_dm; MI.dJT_dm = dJT_dm; MI.dxCG_dm = dxCG_dm;
MI.Jx_dot = Jx_dot; MI.JT_dot = JT_dot;
MI.l_e = l_e;
MI.kappa_x = kx; MI.kappa_T = kT; MI.kappa = diag([kx kT kT]);
end
