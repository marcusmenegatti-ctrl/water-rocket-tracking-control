function u = direccion_riel(P)
%DIRECCION_RIEL  Vector unitario del eje del riel en I (NED).
%   u = g_xi(eta1_lanz) = primera columna de R(eta1_lanz)   (ec. 10)
%   Con phi = 0 y psi = 0: u = [cos(theta_lanz); 0; -sin(theta_lanz)].
R = rotacion_312([P.phi_lanz; P.theta_lanz; P.psi_lanz]);
u = R(:,1);
end
