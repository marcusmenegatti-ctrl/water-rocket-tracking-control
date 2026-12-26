%RUN_SENSITIVITY  Sensitivity to sensor noise and to the initial wind estimate (Section 5.8), initialized estimator.
s = setup_simulation(); P = s.P;
K = [];                                                        % [law, noise level, seed, north error, east error]
for v = 1:3
    K(end+1,:) = [v 0 1 0 0]; %#ok<SAGROW>
    for g = [1 2 4], for k = 1:10, K(end+1,:) = [v g k 0 0]; end, end %#ok<SAGROW>
    for m = [0.5 1 2], for d = [1 0; -1 0; 0 1; 0 -1].', K(end+1,:) = [v 1 1 m*d.']; end, end %#ok<SAGROW>
end
T = NaN(size(K,1), 2); pert = struct('v_w', @(t, x) s.wind(t), 'L_dist', 1e-3, 'descomponer', false);
parfor q = 1:size(K,1)
    c = K(q,:); C = config_duro(s.laws{c(1)}, P, s.G); C.mide_viento = false; C.est_viento = true; C.vrel_solo = false; %#ok<PFBNS>
    C.vw_ini_n = 1; if any(c(4:5)), C.vw_err0 = [c(4); c(5); 0]; end
    n = scale_noise(s.noise, c(2));
    r = fila_metricas_euler(simular_duro(P, P, pert, C, s.ref, struct('servo', s.servo, 'ruido', n, 'seed', c(3))), s.ref, P);
    T(q,:) = r([1 5]);
end
e = hypot(K(:,4), K(:,5));
for g = [0 1 2 4]
    fprintf('noise x%d:      ', g);
    for v = 1:3, k = K(:,1) == v & K(:,2) == g & e == 0; fprintf(' PD-%s %.3f / %.2f ', s.laws{v}, mean(T(k,1)), mean(T(k,2))); end, fprintf('\n');
end
for m = [0.5 1 2]
    fprintf('error %.1f m/s: ', m);
    for v = 1:3, k = K(:,1) == v & abs(e - m) < 1e-9; fprintf(' PD-%s %.3f / %.2f ', s.laws{v}, max(T(k,1)), max(T(k,2))); end, fprintf('\n');
end
save(fullfile(s.results, 'sensitivity.mat'), 'K', 'T');

function n = scale_noise(n, g)
for f = {'sig_gyro','sig_ang','sig_pos','sig_vel','sig_acc'}, n.(f{1}) = g*n.(f{1}); end
end
