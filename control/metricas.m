function M = metricas(S, ref, delta_max)
%METRICAS  Metricas de seguimiento y de actuacion de una simulacion.
%   M = metricas(S, ref, delta_max)
%   Error lateral: componente de e_xi perpendicular a la velocidad de la
%   referencia, t_hat = xi_d_dot/||xi_d_dot|| (la componente a lo largo de
%   t_hat no es controlable, texto tras ec. 27). Tambien se da la
%   componente fuera del plano de vuelo nominal (y_I, Este).
%   Chattering: (i) variacion total de delta por segundo, sum|D delta|/T, y
%   (ii) RMS de alta frecuencia, delta - media movil de 20 ms.

N = numel(S.t);
e_perp = zeros(N,1); e_par = zeros(N,1);
for k = 1:N
    r = ref.eval(S.t(k));
    th = r.dxi/norm(r.dxi);
    e = S.e_xi(k,:).';
    e_par(k)  = th.'*e;
    e_perp(k) = norm(e - th*e_par(k));
end
M.rms_lat   = rms(e_perp);
M.max_lat   = max(e_perp);
M.rms_este  = rms(S.e_xi(:,2));
M.rms_along = rms(e_par);
M.fin_lat   = e_perp(end);
M.dimp      = norm(S.p_imp(1:2) - ref.p_imp(1:2));      % desviacion horizontal del impacto
M.dimp_este = S.p_imp(2) - ref.p_imp(2);
M.dimp_norte = S.p_imp(1) - ref.p_imp(1);
M.t_imp = S.t_imp;
M.max_alpha_t = rad2deg(max(S.alpha_t));
M.max_delta = rad2deg(max(abs(S.d), [], 1));             % [a e r] deg
dphys = mezcla_aletas(S.d.');
M.max_dphys = rad2deg(max(abs(dphys(:))));
Ts = median(diff(S.t));
sat = any(abs(S.dcmd) >= delta_max*(1 - 1e-9), 2);
M.t_sat = sum(sat)*Ts;
M.pct_sat = 100*mean(sat);
T = S.t(end) - S.t(1);
M.TV = rad2deg(sum(abs(diff(S.d)), 1))/T;                % deg/s por canal
nw = max(1, round(0.02/Ts));
M.hf_rms = rad2deg(rms(S.d - movmean(S.d, nw, 1), 1));   % deg por canal
M.hay_nan = any(~isfinite(S.x(:))) || any(~isfinite(S.d(:)));
M.e_perp = e_perp; M.e_par = e_par;
end
