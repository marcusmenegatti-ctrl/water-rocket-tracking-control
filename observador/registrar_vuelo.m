function R = registrar_vuelo(P, pert, C, ref, Sa, Sb, info)
%REGISTRAR_VUELO  Vuelo en lazo cerrado (PD-PD 'hibrida', SIN observador) grabado a 1 kHz.
%   R = registrar_vuelo(P, pert, C, ref, Sa, Sb, info)
%   El control usa el estado real (como en simular_lazo_cerrado.m). En cada
%   muestra se graba d_true (aux.d_true, ec. 8), la deflexion aplicada y las
%   salidas de dos configuraciones de sensores, Sa y Sb (llamadas a sensores.m
%   en orden de t creciente). El observador se evalua despues, fuera de linea,
%   con R.Ya o R.Yb y R.U unicamente.
%   Propulsion (0 <= t < t_on, delta = 0): estado interpolado (pchip) sobre la
%   salida de fase_propulsion (ode45, RelTol 1e-10). Fase balistica: las
%   muestras de simular_lazo_cerrado (Ts = 1 ms).
S = simular_lazo_cerrado(P, pert, C, ref, true);
[Tp, ip] = unique(S.Tp); Xp = S.Xp(ip,:);
tp = (0:1e-3:S.t_on).'; tp = tp(tp < S.t_on);
Xpi = interp1(Tp, Xp, tp, 'pchip');
tk = [tp; S.t]; X = [Xpi; S.x]; U = [zeros(numel(tp),3); S.d];
N = numel(tk);
D = zeros(N,6);
Ya = zeros(N, size(Sa.C,1) + 3*(isfield(Sa,'usa_acel') && Sa.usa_acel));   % +3 filas del acelerometro
Yb = zeros(N, size(Sb.C,1) + 3*(isfield(Sb,'usa_acel') && Sb.usa_acel));
rsa = []; rsb = [];
for k = 1:N
    xk = X(k,:).'; if tk(k) >= S.t_on, xk(13) = 0; end
    [dxk, a] = dinamica_cohete(tk(k), xk, U(k,:).', P, pert);
    D(k,:) = a.d_true.';
    [y, ia] = sensores(tk(k), xk, dxk, U(k,:).', P, Sa, rsa); rsa = ia.rs; Ya(k,:) = y.';
    [y, ib] = sensores(tk(k), xk, dxk, U(k,:).', P, Sb, rsb); rsb = ib.rs; Yb(k,:) = y.';
end
% salida del riel: primera muestra con omega_dot permitido (fuera del riel)
u_r = direccion_riel(P);
s = (X(:,1:3) - P.pos_lanz.')*u_r;
t_riel = tk(find(s >= P.L_riel, 1));
R = struct('tk', tk, 'X', X, 'U', U, 'D', D, 'Ya', Ya, 'Yb', Yb, 't_on', S.t_on, ...
           't_riel', t_riel, 'info', info, 'p_imp', S.p_imp);
end
