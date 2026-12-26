function ref = referencia(P, dt_ref, T_ext)
%REFERENCIA  Trayectoria deseada xi_d(t), xi_d_dot, xi_d_ddot = vuelo nominal.
%   ref = referencia(P, dt_ref, T_ext)
%   Vuelo nominal en lazo abierto: sin viento y con aletas fijas (delta = 0).
%   Es la trayectoria factible que pide el texto tras la ec. (27).
%     - Propulsion: fase_propulsion.m (misma funcion que usa el lazo
%       cerrado, para que en t_on ambos estados coincidan exactamente).
%     - Fase balistica: ode45 (RelTol 1e-11) en una malla uniforme dt_ref
%       desde t_on hasta t_on + T_ext. La planta no tiene suelo, asi que la
%       referencia se prolonga mas alla del impacto (sirve si el lazo
%       cerrado vuela un poco mas que la referencia).
%     - xi_d_ddot se evalua con la planta en cada nodo (exacto), y las tres
%       senales se interpolan con splines cubicos.
%   Campos: ref.eval(t) -> struct(xi, dxi, ddxi); ref.t, ref.X (estado
%   completo nominal), ref.t_on, ref.x_on, ref.t_imp, ref.p_imp.

if nargin < 2 || isempty(dt_ref), dt_ref = 1e-3; end
if nargin < 3 || isempty(T_ext),  T_ext  = 6;    end

pert0 = struct('v_w', zeros(3,1));
[t_on, x_on, Tp, Xp, t_riel] = fase_propulsion(P, pert0);

f = @(t, x) dinamica_cohete(t, x, zeros(3,1), P, pert0);
tspan = t_on + (0:dt_ref:T_ext).';
opts = odeset('RelTol', 1e-11, 'AbsTol', 1e-12, 'MaxStep', 5e-3);
[tt, xx] = ode45(f, tspan, x_on, opts);

N = numel(tt);
ddxi = zeros(N, 3);
for k = 1:N
    dx = dinamica_cohete(tt(k), xx(k,:).', zeros(3,1), P, pert0);
    ddxi(k,:) = dx(4:6).';
end
Y  = [xx(:,1:3), xx(:,4:6), ddxi].';          % 9xN
pp = spline(tt.', Y);
% Sobreaceleracion xi_d_dddot: derivada del spline cubico de xi_d_ddot
% (piezas cuadraticas). La usa la derivada analitica de n (lazo_externo.m).
[br, cf, L, ord, dim] = unmkpp(pp);
cf3 = reshape(cf, dim(1), L, ord);            % 9 x L x 4
cj  = cf3(7:9, :, :);
cj  = cat(3, 3*cj(:,:,1), 2*cj(:,:,2), cj(:,:,3));
ppj = mkpp(br, reshape(cj, 3*L, 3), 3);

ref.pp  = pp; ref.ppj = ppj;
ref.eval = @(t) evaluar(pp, ppj, t);
ref.t = tt; ref.X = xx; ref.ddxi = ddxi;
ref.t_on = t_on; ref.x_on = x_on; ref.t_riel = t_riel;
ref.Tp = Tp; ref.Xp = Xp;

% Impacto (z_I = 0 bajando): se refina con fzero sobre el spline
k = find(xx(1:end-1,3) < 0 & xx(2:end,3) >= 0 & (1:N-1).' > 10, 1);
if isempty(k)
    ref.t_imp = NaN; ref.p_imp = NaN(3,1);
else
    fz = @(t) subsref(ppval(pp, t), struct('type', '()', 'subs', {{3}}));
    ref.t_imp = fzero(fz, [tt(k), tt(k+1)]);
    y = ppval(pp, ref.t_imp);
    ref.p_imp = y(1:3);
end
end

function r = evaluar(pp, ppj, t)
y = ppval(pp, t);
r.xi = y(1:3); r.dxi = y(4:6); r.ddxi = y(7:9); r.dddxi = ppval(ppj, t);
end
