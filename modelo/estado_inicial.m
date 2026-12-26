function x0 = estado_inicial(P)
%ESTADO_INICIAL  Estado inicial (13x1) sobre el riel, en reposo.
%   x0 = [pos_lanz; 0;0;0; phi_lanz; theta_lanz; psi_lanz; 0;0;0; m_a0]
x0 = [P.pos_lanz(:); zeros(3,1); P.phi_lanz; P.theta_lanz; P.psi_lanz; zeros(3,1); P.m_a0];
end
