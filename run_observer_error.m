%RUN_OBSERVER_ERROR  Relative RMS error of the disturbance observer, outside the loop, in six flights (Section 5.3).
s = setup_simulation(); P = s.P; C = config_control('PD', P);
z = zeros(13,1);
ideal = config_sensores(P, 'sigma', z, 'bias', z, 'tau', z, 'fs', 1000*ones(13,1), 'lat', z, 'perdida', false(13,1), ...
    'gnss_perdida', [], 'usa_acel', true, 'acel_sig', zeros(3,1), 'acel_bias', zeros(3,1));
E = escenarios_observador(2026, 5); pe = cell(6,1); tg = NaN(6,1);
pe{1} = struct('v_w', @(t, x) s.wind(t), 'L_dist', 1e-3); tg(1) = 1.0;
for i = 1:5, vw = E{i}.vw; pe{i+1} = struct('v_w', @(t, x) vw(t)); tg(i+1) = E{i}.tg; end
rel = NaN(6,6);
parfor i = 1:6
    Sb = s.sensors; Sb.semilla = 100 + i;
    F = registrar_vuelo(P, pe{i}, C, s.ref, ideal, Sb, struct('nombre', sprintf('ev%02d', i)));
    Oa = struct('tras','acelerometro','escala','levant','Dbar',s.Dbar,'S',ideal); Ob = Oa; Ob.S = s.sensors;
    Da = correr_observador(F, F.Ya, P, Oa); Db = correr_observador(F, F.Yb, P, Ob);
    F.t_riel = F.t_on + 0.045;
    M = metricas_observador(F, Db, Da, F.t_on + 0.05, tg(i)); rel(i,:) = M.rel;
end
fprintf('Median relative RMS error [%%]: D_xi,x %.2f | D_xi,y %.2f | D_xi,z %.2f | D_om,q %.2f | D_om,r %.2f\n', ...
    100*median(rel(:,[1 2 3 5 6]), 1, 'omitnan'));
