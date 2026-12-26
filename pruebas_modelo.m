%PRUEBAS_MODELO  Verificaciones unitarias de la planta (sin control).
%   matlab -batch pruebas_modelo
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'params'), fullfile(here, 'modelo'));
P = params_supuestos(params_cohete());
ok = true;
chk = @(nombre, cond) fprintf('[%s] %s\n', ternario(cond), nombre);

%% 1) R = Rz Rx Ry, ortonormal (ec. 5)
eta = [0.3; -0.7; 1.1];
Rz = @(a)[cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
Rx = @(a)[1 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)];
Ry = @(a)[cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)];
R = rotacion_312(eta);
e1 = norm(R - Rz(eta(3))*Rx(eta(1))*Ry(eta(2))); e2 = norm(R.'*R - eye(3));
c = e1 < 1e-14 && e2 < 1e-14; ok = ok && c; chk(sprintf('R = Rz*Rx*Ry y ortonormal (%.1e, %.1e)', e1, e2), c);

%% 2) Winv: R_dot = R [omega]x con eta_dot = Winv*omega (ecs. 3, 7)
w = [0.4; -0.2; 0.9]; h = 1e-6;
Rd = (rotacion_312(eta + h*Winv_312(eta)*w) - rotacion_312(eta - h*Winv_312(eta)*w))/(2*h);
S = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
e3 = norm(Rd - R*S);
c = e3 < 1e-8; ok = ok && c; chk(sprintf('dR/dt = R [w]x con Winv (err %.1e)', e3), c);

%% 3) dJ/dm_a analitico vs diferencias finitas
m = 0.3; dm = 1e-6;
M0 = masa_inercia(m, 0, P); Mp = masa_inercia(m+dm, 0, P); Mm = masa_inercia(m-dm, 0, P);
e4 = abs((Mp.JT - Mm.JT)/(2*dm) - M0.dJT_dm); e5 = abs((Mp.x_CG - Mm.x_CG)/(2*dm) - M0.dxCG_dm);
e6 = abs((Mp.Jx - Mm.Jx)/(2*dm) - M0.dJx_dm);
c = max([e4 e5 e6]) < 1e-7; ok = ok && c; chk(sprintf('dJT/dm, dxCG/dm, dJx/dm (err %.1e, %.1e, %.1e)', e4, e5, e6), c);

%% 3b) Agua irrotacional en alabeo (decision de los autores): J_x = Ix_c, kappa_x = 0
Eb = empuje(P.m_a0, P); Mb = masa_inercia(P.m_a0, Eb.mdot_a, P);
c = Mb.Jx == P.Ix_c && Mb.kappa_x == 0 && Mb.Jx_dot == 0 && Mb.kappa_T > 0; ok = ok && c;
chk(sprintf('J_x = Ix_c = %.2e, kappa_x = %g, kappa_T = %.4f (> 0) con tanque lleno', Mb.Jx, Mb.kappa_x, Mb.kappa_T), c);

%% 4) Signos de la fuerza normal y de los momentos (caso numerico)
% Vuelo horizontal hacia el norte a 20 m/s. Nariz levantada 5 grados
% (theta = +5 deg, nariz por encima de v).
Rn = rotacion_312([0; deg2rad(5); 0]);
A = aerodinamica([20;0;0], Rn, [0;0;0], [0;0;0], 0.2, P);
F_I = Rn*A.F_B_N;
c = A.alpha > 0 && A.F_B_N(3) < 0 && F_I(3) < 0 && A.M_B(2) < 0; ok = ok && c;
chk(sprintf('nariz arriba: alpha=%.2f deg, Fz_B=%.3f N, Fz_I=%.3f N (arriba), M=%.4f N m (baja la nariz)', ...
    rad2deg(A.alpha), A.F_B_N(3), F_I(3), A.M_B(2)), c);
% Nariz 5 grados a la derecha (psi = +5 deg): nariz a la derecha de v -> beta < 0
Rn = rotacion_312([0; 0; deg2rad(5)]);
A = aerodinamica([20;0;0], Rn, [0;0;0], [0;0;0], 0.2, P);
F_I = Rn*A.F_B_N;
c = A.beta < 0 && A.F_B_N(2) > 0 && F_I(2) > 0 && A.M_B(3) < 0; ok = ok && c;
chk(sprintf('nariz derecha: beta=%.2f deg, Fy_B=%.3f N, Fy_I=%.3f N (derecha/este), N=%.4f N m (nariz a la izq.)', ...
    rad2deg(A.beta), A.F_B_N(2), F_I(2), A.M_B(3)), c);

%% 5) Momento de control consistente con la fuerza de aleta: M = r x F
A = aerodinamica([20;0;0], eye(3), [0;0;0], [0;0;0], 0.2, P);
ra = [-(P.x_alet - 0.2); 0; 0];
Mcalc = [cross(ra, A.Fd_B(:,2)), cross(ra, A.Fd_B(:,3))];
e7 = norm(Mcalc(2:3,:) - A.Md_B(2:3,2:3));
c = e7 < 1e-12; ok = ok && c;
chk(sprintf('M_control = r_aleta x F_aleta (err %.1e); b_q<0: %d, b_r>0: %d', e7, A.Md_B(2,2) < 0, A.Md_B(3,3) > 0), c);

%% 6) Empuje inicial y corte
E0 = empuje(P.m_a0, P); E1 = empuje(0, P);
c = E0.T > 0 && E1.T == 0 && E1.mdot_a == 0; ok = ok && c;
chk(sprintf('empuje inicial %.1f N, v_e = %.2f m/s; con m_a = 0: T = %g', E0.T, E0.v_e, E1.T), c);

%% 7) Sin NaN con V = 0 y con phi = 90 deg
[dx, ~] = dinamica_cohete(0, [0;0;0; 0;0;0; pi/2;0.3;0; 0.1;0.1;0.1; 0], [0.1;0.1;0.1], P, []);
c = all(isfinite(dx)); ok = ok && c; chk('V = 0 y phi = 90 deg sin NaN/Inf', c);

%% 8) Descomposicion ecs. (8)-(9): dx(1:12) = F_nom + Gu_nom*delta + E*d_true
% Estado fuera del riel, con viento, delta ~= 0, omega ~= 0, propulsion activa
xs = [5; 1; -6;  14; 2; -9;  0.2; 0.5; 0.1;  0.3; -0.4; 0.2;  0.2];
Pm = P; Pm.CN_alpha = 1.2*P.CN_alpha; Pm.C_D = 0.8*P.C_D; Pm.Cmq = 0.7*P.Cmq;
Pm.m_c = 1.05*P.m_c; Pm.C_nd = 0.9*P.C_nd; Pm.x_cp = P.x_cp + 0.01; Pm.P0 = 0.95*P.P0;
casos = { 'viento',              struct('v_w', [1; 3; -0.5]),                                  [0; 0; 0];
          'viento + delta',      struct('v_w', [1; 3; -0.5]),                                  [0.05; -0.1; 0.08];
          'viento + delta + P_modelo + externas', ...
              struct('v_w', [1; 3; -0.5], 'P_modelo', Pm, 'D_xi', [0.1; -0.2; 0.3], ...
                     'D_omega', [0.5; -1; 2], 'L_dist', 0.002),                                [0.05; -0.1; 0.08];
          'delta saturada (0.5 rad)', struct('v_w', [0; 3; 0], 'P_modelo', Pm),                 [0.5; -0.5; 0.5] };
for k = 1:size(casos, 1)
    [dxk, a] = dinamica_cohete(0.01, xs, casos{k,3}, P, casos{k,2});
    res = dxk(1:12) - (a.F_nom + a.Gu_nom*a.delta + a.E*a.d_true);
    e8 = norm(res)/max(1, norm(dxk(1:12)));
    c = e8 < 1e-13 && ~a.en_riel; ok = ok && c;
    chk(sprintf('dx = F + Gu*delta + E*d (%s): err rel %.1e, |d_viento| %.3f, |d_modelo| %.3f', ...
        casos{k,1}, e8, norm(a.d_viento), norm(a.d_modelo)), c);
end
% Sobre el riel (la reaccion del riel entra en Delta)
x0 = estado_inicial(P); x0(4:6) = 3*direccion_riel(P);
[dxk, a] = dinamica_cohete(0.005, x0, [0.1; 0.1; 0.1], P, struct('v_w', [0; 3; 0], 'P_modelo', Pm));
e9 = norm(dxk(1:12) - (a.F_nom + a.Gu_nom*a.delta + a.E*a.d_true));
c = e9 < 1e-10 && a.en_riel && norm(a.d_riel) > 0; ok = ok && c;
chk(sprintf('descomposicion en el riel: err %.1e, |d_riel| = %.2f', e9, norm(a.d_riel)), c);
% Vuelo nominal: sin viento, modelo exacto, fuera del riel -> d = 0
[~, a] = dinamica_cohete(0.01, xs, [0.05; -0.1; 0.08], P, []);
c = norm(a.d_true) == 0; ok = ok && c;
chk(sprintf('sin viento y modelo exacto: |d_true| = %g', norm(a.d_true)), c);

%% 9) Sensores, modo seleccion sin ruido ni sesgo ni latencia: y = C x
S0 = config_sensores(P);
S0.sigma(:) = 0; S0.bias(:) = 0; S0.lat(:) = 0; S0.gnss_perdida = [];
rsx = [];
[y, inf9] = sensores(0.2, xs, zeros(13,1), zeros(3,1), P, S0, rsx);
e10 = norm(y - S0.C*xs(1:12));
c = e10 == 0 && size(S0.C,1) == 13 && size(S0.C,2) == 12; ok = ok && c;
chk(sprintf('sensores sin ruido: |y - C x| = %g (C de %dx%d)', e10, size(S0.C)), c);
% rank(C E): con la C por defecto, C E_xi = I3 (velocidad GNSS) y C E_omega = I3 (giroscopo)
Em = a.E;
CE = S0.C*Em;
c = rank(CE) == 6 && isequal(CE(4:6,1:3), eye(3)) && isequal(CE(10:12,4:6), eye(3)); ok = ok && c;
chk(sprintf('rank(C E) = %d (= dim d = 6); rank(C E_xi) = %d, rank(C E_omega) = %d', ...
    rank(CE), rank(S0.C*Em(:,1:3)), rank(S0.C*Em(:,4:6))), c);

%% 10) Acelerometro opcional: y_a (sin ruido ni sesgo) = h_a + J_a delta + K_a d_true
S1 = S0; S1.usa_acel = true; S1.acel_sig(:) = 0; S1.acel_bias(:) = 0; S1.acel_sat = inf;
pk = struct('v_w', [1; 3; -0.5], 'D_xi', [0.1; -0.2; 0.3], 'D_omega', [0.5; -1; 2]);
dl = [0.05; -0.1; 0.08];
[dxk, a] = dinamica_cohete(0.01, xs, dl, P, pk);
[y, i10] = sensores(0.01, xs, dxk, dl, P, S1, []);
ya = y(end-2:end);
e11 = norm(ya - (i10.h_a + i10.J_a*dl + i10.K_a*a.d_true));
c = e11 < 1e-10; ok = ok && c;
chk(sprintf('acelerometro: |y_a - (h_a + J_a u + K_a d)| = %.1e (f = %.1f g)', e11, norm(ya)/9.81), c);

if ok, fprintf('\nTODAS LAS PRUEBAS PASAN\n'); else, fprintf('\nHAY PRUEBAS QUE FALLAN\n'); end

function s = ternario(c)
if c, s = ' OK '; else, s = 'FALLA'; end
end
