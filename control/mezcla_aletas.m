function [delta_phys, M, Mpinv] = mezcla_aletas(delta)
%MEZCLA_ALETAS  Deflexiones virtuales -> fisicas (pseudoinversa de la ec. 15).
%   [delta_phys, M, Mpinv] = mezcla_aletas(delta)
%     delta      : 3xN, [delta_a; delta_e; delta_r] (orden de la planta)
%     delta_phys : 4xN, [delta_1; delta_2; delta_3; delta_4]
%
%   Ec. (15): [delta_e; delta_r; delta_a] = M delta_phys, con
%     M = 1/4 [0 2 0 2; 2 0 2 0; 1 -1 -1 1].
%   Las filas de M son ortogonales, M M' = diag(1/2, 1/2, 1/4), y
%   pinv(M) = M' (M M')^-1 = [0 1 1; 1 0 -1; 0 1 -1; 1 0 1] (sobre [de; dr; da]):
%     delta_1 = delta_r + delta_a,  delta_2 = delta_e - delta_a,
%     delta_3 = delta_r - delta_a,  delta_4 = delta_e + delta_a.
%   Es la solucion de norma minima: reparte cada deflexion virtual entre el
%   par de aletas correspondiente, y el alabeo diferencial entre las cuatro.
%   NOTA: el articulo no fija el sentido positivo de cada aleta fisica
%   respecto a la convencion de la planta (delta_e > 0 = borde de salida de
%   las aletas horizontales hacia +Z_B). La mezcla se toma tal cual.
%   NOTA: la planta satura las virtuales a +-17 deg; una fisica puede llegar
%   a |delta_e| + |delta_a|. Se reporta max|delta_phys|.

M = 0.25*[0 2 0 2; 2 0 2 0; 1 -1 -1 1];     % ec. (15)
Mpinv = pinv(M);                            % = [0 1 1; 1 0 -1; 0 1 -1; 1 0 1]
d_era = [delta(2,:); delta(3,:); delta(1,:)];   % orden de la ec. (15): [de; dr; da]
delta_phys = Mpinv*d_era;
end
