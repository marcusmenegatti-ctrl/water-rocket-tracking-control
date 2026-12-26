function E = empuje(m_a, P)
%EMPUJE  Empuje del chorro de agua (ec. 19) con corte de fase.
%   E = empuje(m_a, P) devuelve el struct E con:
%     E.T      [N]      empuje, a lo largo de +X_B (F_PB = [T,0,0]')
%     E.mdot_a [kg/s]   flujo masico de agua (<= 0)
%     E.v_e    [m/s]    velocidad de salida del agua
%     E.P_aire [Pa]     presion absoluta del aire en la camara
%     E.V_aire [m3]     volumen instantaneo de aire
%
%   Corte de fase: v_e = 0 si m_a <= 0 o P_aire <= P_atm.
%   Solo se modela la fase de agua (como en el articulo). La fase de aire
%   residual no se modela.

m_a = max(m_a, 0);

% Volumen expulsado: (1/rho_f)*int_0^t mdot_a = (m_a - m_a0)/rho_f, por lo que
% el denominador de ec. (19) es V0 - (m_a - m_a0)/rho_f = V0 + (m_a0 - m_a)/rho_f.
V_aire = P.V0 + (P.m_a0 - m_a)/P.rho_agua;
P_aire = P.P0*(P.V0/V_aire)^P.gamma;                % expansion adiabatica, ec. (19)

if m_a <= 0 || P_aire <= P.P_atm
    v_e = 0;                                         % corte de fase
else
    v_e = sqrt(2/P.rho_agua*(P_aire - P.P_atm));     % ec. (19)
end

mdot_a = -P.A_tob*v_e*P.rho_agua;                    % mdot_a = -A_t v_e rho_f (texto de ec. 19)
T      = abs(mdot_a)*v_e;                            % T = |mdot_a| v_e (texto de ec. 19)

E.T = T; E.mdot_a = mdot_a; E.v_e = v_e; E.P_aire = P_aire; E.V_aire = V_aire;
end
