%RUN_MEASURED_WIND  Measured wind, nominal tuning, no servo and no noise (Section 5.4).
s = setup_simulation(); P = s.P;
pert = struct('v_w', @(t, x) s.wind(t), 'L_dist', 1e-3);
f2 = struct('CN_alpha',0.85,'C_nd',1.15,'Cmq',0.7,'Cnr',0.7,'Clp',0.7,'Cld',1.2);   % test (ii)
f3 = struct('CN_alpha',1.15,'C_nd',0.85,'Cmq',1.3,'Cnr',1.3,'Clp',1.3,'Cld',0.8);   % test (iii)
show = @(n, m) fprintf('%-18s cross-track RMS %.3f m | impact %.3f m | max|delta| %.2f deg | delta_e HF %.3f deg\n', ...
    n, m.rms_lat, m.dimp, max(m.max_delta), m.hf_rms(2));
show('open loop', metricas(simular_lazo_cerrado(P, pert, config_control('PD', P), s.ref, false), s.ref, P.delta_max));
fs = {f2, f3}; tn = {'(ii)', '(iii)'};
for j = 1:2
    for v = 1:3
        C = config_control(s.laws{v}, P); C.factores = fs{j};
        show(sprintf('%s PD-%s', tn{j}, s.laws{v}), metricas(simular_lazo_cerrado(P, pert, C, s.ref, true), s.ref, P.delta_max));
    end
end
