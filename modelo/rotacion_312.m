function R = rotacion_312(eta1)
%ROTACION_312  Matriz de rotacion de B (FRD) a I (NED), Euler 3-1-2.
%   R = rotacion_312([phi; theta; psi])
%   R = Rz(psi)*Rx(phi)*Ry(theta)            % ec. (10)
%   La primera columna es g_xi(eta1) = direccion de X_B (nariz) en I
%   (ec. (2) y texto tras ec. (10)).

phi = eta1(1); th = eta1(2); psi = eta1(3);
cf = cos(phi); sf = sin(phi);
ct = cos(th);  st = sin(th);
cp = cos(psi); sp = sin(psi);

% ec. (10)
R = [ cp*ct - sp*sf*st,  -sp*cf,  cp*st + sp*sf*ct;
      sp*ct + cp*sf*st,   cp*cf,  sp*st - cp*sf*ct;
     -cf*st,              sf,     cf*ct ];
end
