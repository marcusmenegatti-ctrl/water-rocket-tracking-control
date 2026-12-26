function M = metricas_duras(S, ref, dmax, t_pert)
%METRICAS_DURAS  Metricas del lazo externo e interno para las pruebas duras.
%   M = metricas_duras(S, ref, dmax, t_pert)
%   Lazo externo: RMS lateral, desviacion de impacto, saturacion (aleta fisica).
%   Lazo interno (magnitudes REALES, no medidas):
%     rms_eq, rms_er   RMS de e_q y e_r [deg] (desde t_pert, o desde la activacion)
%     t_conv_q/r       tiempo desde t_pert hasta que la media movil de 50 ms de
%                      |e| queda por debajo de 0.1 deg hasta el final de la
%                      ventana [t_pert, t_pert + 2 s] (Inf si no converge)
%     res_q/r          error residual: media de |e| en [t_pert + 1, t_pert + 2] s [deg]
%     t_conv_p, res_p  lo mismo para p, con umbral de 1 deg/s (alabeo)
%     TV               variacion total de las aletas fisicas aplicadas [deg/s]
%     hf               RMS de alta frecuencia de las aletas fisicas (delta - media de 20 ms) [deg]
%   La media movil de 50 ms en t_conv evita que el ruido (0.1 deg) impida
%   declarar la convergencia; es un SUPUESTO del criterio.
if nargin < 4 || isempty(t_pert), t_pert = S.t(1); end
r2d = 180/pi;
M = metricas(S, ref, dmax);                         % rms_lat, dimp, max_alpha_t, ...
Ts = median(diff(S.t)); T = S.t(end) - S.t(1);
sat = any(abs(S.dphys_cmd) >= dmax*(1 - 1e-9), 2) | any(abs(S.dcmd) >= dmax*(1 - 1e-9), 2);
M.t_sat_f = sum(sat)*Ts;
M.TV_f = r2d*sum(sum(abs(diff(S.dphys)), 1))/T/4;   % media por aleta
nw = max(1, round(0.02/Ts));
M.hf_f = r2d*mean(rms(S.dphys - movmean(S.dphys, nw, 1), 1));
M.max_dphys = r2d*max(abs(S.dphys(:)));
k = S.t >= t_pert;
if any(k) && ~all(isnan(S.e_q))
    M.rms_eq = r2d*rms(S.e_q(k)); M.rms_er = r2d*rms(S.e_r(k));
    [M.t_conv_q, M.res_q] = conv(S.t, r2d*S.e_q, t_pert, 0.1, Ts);
    [M.t_conv_r, M.res_r] = conv(S.t, r2d*S.e_r, t_pert, 0.1, Ts);
    [M.t_conv_p, M.res_p] = conv(S.t, r2d*S.x(:,10), t_pert, 1.0, Ts);
    M.rms_p = r2d*rms(S.x(k,10));
else
    [M.rms_eq, M.rms_er, M.t_conv_q, M.t_conv_r, M.res_q, M.res_r, M.t_conv_p, M.res_p, M.rms_p] = deal(NaN);
end
M.nan = any(~isfinite(S.x(:)));
end

function [tc, res] = conv(t, e, t0, umbral, Ts)
w = t >= t0 & t <= t0 + 2;
tw = t(w); ew = movmean(abs(e(w)), max(1, round(0.05/Ts)));
if isempty(tw), tc = NaN; res = NaN; return; end
fuera = find(ew > umbral, 1, 'last');
if isempty(fuera), tc = 0;
elseif fuera == numel(ew), tc = Inf;
else, tc = tw(fuera + 1) - t0;
end
kr = t >= t0 + 1 & t <= t0 + 2;
res = mean(abs(e(kr)));
end
