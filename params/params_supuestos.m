function P = params_supuestos(P)
%PARAMS_SUPUESTOS  Completa el struct de params_cohete() con lo que falta.
%   P = params_supuestos(params_cohete())
%
%   No modifica ningun campo que ya exista en P (los datos de los autores
%   mandan). Solo agrega campos ausentes. Cada valor lleva su fuente:
%     - "DATO DE LOS AUTORES": dado por los autores, pero no incluido en
%       params_cohete.m.
%     - "SUPUESTO": valor elegido para la simulacion.
%
%   Mapeo de nombres articulo -> struct (sin campos nuevos):
%     C_Ndelta = P.C_nd, C_l_delta_a = P.Cld, x_aleta = P.x_alet,
%     x_CP = P.x_cp, S_ref = P.S, rho = P.rho_air, rho_f = P.rho_agua,
%     A_t = P.A_tob, r_t = P.r_tob, C_lp = P.Clp, C_mq = P.Cmq,
%     C_nr = P.Cnr, C_Nalpha = P.CN_alpha.

%% ============ LANZAMIENTO (DATOS DE LOS AUTORES) ==========================
P = def(P, 'theta_lanz', deg2rad(45)); % [rad] DATO DE LOS AUTORES: elevacion del riel sobre la horizontal
P = def(P, 'L_riel',     0.20);        % [m]   DATO DE LOS AUTORES: longitud del riel

%% ============ LANZAMIENTO (SUPUESTOS) ==================================
P = def(P, 'psi_lanz', 0);            % [rad] SUPUESTO: rumbo del riel = norte (X_I). Solo fija la orientacion del plano de vuelo.
P = def(P, 'phi_lanz', 0);            % [rad] SUPUESTO: alabeo inicial nulo (aletas en cruz alineadas con Y_B, Z_B)
P = def(P, 'pos_lanz', [0;0;0]);      % [m]   SUPUESTO: origen NED en la posicion inicial del cohete (z = 0 es el suelo)
P = def(P, 'usa_riel', true);         % bandera: restringe el movimiento al eje del riel hasta recorrer L_riel
P = def(P, 'tol_riel', 1e-6);         % [m]   tolerancia lateral para detectar que el cohete sigue en el riel (numerica)

%% ============ AERODINAMICA =============================================
% P.CA esta descrito en params_cohete.m como "coef. de arrastre" (OpenRocket).
% Se usa como C_D en D = qbar*C_D, con D a lo largo de -v_hat (ec. 6).
% El articulo actualizado (ec. 6) usa C_D a lo largo de -v_hat. Nota: C_A
% (axial) y C_D solo coinciden para alpha_t = 0.
P = def(P, 'C_D', P.CA);              % [-] tomado de P.CA (dato de los autores)

%% ============ ACTUADOR =================================================
P = def(P, 'satura_delta', true);     % la planta satura cada deflexion virtual en +-P.delta_max
                                      % SUPUESTO: la saturacion fisica es por aleta; saturar las
                                      % virtuales es una aproximacion.

%% ============ ORIGEN DE LOS SUPUESTOS DE MASA/INERCIA ==================
% El modelo de agua (cilindro de radio P.r pegado a la tobera) no necesita
% parametros nuevos: usa P.r, P.x_tob, P.rho_agua, P.m_c, P.x_cg_c,
% P.Ix_c, P.Iy_c. Ver masa_inercia.m (todo marcado SUPUESTO alli).
end

function P = def(P, campo, valor)
if ~isfield(P, campo)
    P.(campo) = valor;
end
end
