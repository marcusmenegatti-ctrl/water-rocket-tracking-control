function Dh = correr_observador(R, Y, P, O)
%CORRER_OBSERVADOR  Ejecuta observador.m fuera de linea sobre un vuelo grabado.
%   Dh = correr_observador(R, Y, P, O)   (Y = R.Ya o R.Yb; solo se usan t, y, u)
N = numel(R.tk); Dh = zeros(N, 6); xo = [];
for k = 1:N
    [dh, xo] = observador(R.tk(k), Y(k,:).', R.U(k,:).', xo, P, O);
    Dh(k,:) = dh.';
end
end
