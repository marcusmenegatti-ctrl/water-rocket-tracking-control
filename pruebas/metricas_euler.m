function M = metricas_euler(S)
%METRICAS_EULER  Metricas de apuntado en angulos de Euler 3-1-2 (solo PRESENTACION).
%   M = metricas_euler(S)     S: salida de simular_duro (lazo cerrado)
%   El control no cambia: sigue usando los errores de marco cuerpo e_q, e_r (ecs. 28-29).
%   Aqui se expresa el mismo seguimiento de n en angulos de Euler (R = Rz(psi) Rx(phi) Ry(theta),
%   ec. 10), con los angulos deseados que alinean X_B con n conservando el alabeo ACTUAL phi:
%     R e1 = [c_psi c_th - s_psi s_phi s_th;  s_psi c_th + c_psi s_phi s_th;  -c_phi s_th] = n
%     sin(theta_d) = -n3/cos(phi)                                  (theta_d en [-90, 90] deg)
%     psi_d = atan2(n2, n1) - atan2(sin(phi) sin(theta_d), cos(theta_d))
%   Errores: dth = theta - theta_d, dpsi = psi - psi_d (envuelto a +-180 deg), dphi = phi - phi_0,
%   con phi_0 = phi(t_on). Estados REALES de la planta (S.x) y n del controlador (S.n), igual
%   que e_q, e_r en simular_duro.
%
%   Correspondencia con las metricas de marco cuerpo (MISMAS ventanas) [deg]:
%     rms_eq, rms_er (metricas_duras, t >= t_on)          -> rms_dth, rms_dps
%     RMS|e|, max|e|, |e| = sqrt(e_q^2 + e_r^2),
%       t >= t_on + 0.1 s          -> rms_eu, max_eu con sqrt(dth^2 + dpsi^2)
%     max_dph = max |phi - phi_0| en t >= t_on (solo dato para el texto)
%   Devuelve tambien las de marco cuerpo (rms_eq, rms_er, rms_e, max_e) para comprobar que se
%   reproducen las tablas, y chk = max |R(phi, theta_d, psi_d) e1 - n| (debe ser ~1e-16).
%   n_sat: muestras con |n3| > |cos(phi)| (sin solucion con ese alabeo; se satura sin(theta_d)).
r2d = 180/pi;
n = S.n./vecnorm(S.n, 2, 2); ph = S.x(:,7); th = S.x(:,8); ps = S.x(:,9);
s = -n(:,3)./cos(ph);
thd = asin(max(-1, min(1, s)));
psd = atan2(n(:,2), n(:,1)) - atan2(sin(ph).*sin(thd), cos(thd));
dth = th - thd; dps = mod(ps - psd + pi, 2*pi) - pi; dph = ph - ph(1);
k0 = S.t >= S.t_on;                                   % ventana de metricas_duras (t_pert = t_on)
k1 = S.t >= S.t_on + 0.1;                             % ventana de |e|
eu = hypot(dth, dps); eb = hypot(S.e_q, S.e_r);
M.rms_dth = r2d*rms(dth(k0)); M.rms_dps = r2d*rms(dps(k0));
M.rms_eu = r2d*rms(eu(k1));   M.max_eu = r2d*max(eu(k1));
M.max_dph = r2d*max(abs(dph(k0)));
M.rms_eq = r2d*rms(S.e_q(k0)); M.rms_er = r2d*rms(S.e_r(k0));
M.rms_e = r2d*rms(eb(k1));    M.max_e = r2d*max(eb(k1));
% RMS por angulo en la ventana t >= t_on + 0.1 s
M.rms_dth_k1 = r2d*rms(dth(k1)); M.rms_dps_k1 = r2d*rms(dps(k1)); M.rms_dph_k1 = r2d*rms(dph(k1));
M.n_sat = sum(abs(s) > 1);
M.chk = 0;
for k = 1:numel(S.t)
    if any(~isfinite([ph(k) thd(k) psd(k)])) || any(~isfinite(n(k,:))), continue; end
    R = rotacion_312([ph(k); thd(k); psd(k)]); M.chk = max(M.chk, norm(R(:,1) - n(k,:).'));
end
end
