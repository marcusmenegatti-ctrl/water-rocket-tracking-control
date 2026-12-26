%RUN_UNMEASURED_WIND  Unmeasured wind, matched tuning, servo and sensor noise, nominal plant:
%   crosswind with gust, ideal information, oblique wind, and wind-estimator initialization.
s = setup_simulation(); P = s.P;
U = @(t) 1.2 + 0.3*sin(2*pi*0.5*t); psi_w = @(t) deg2rad(45 + 25*sin(2*pi*t));
oblique = @(t) U(t)*[cos(psi_w(t)); sin(psi_w(t)); 0];
winds = {s.wind, oblique}; wn = {'crosswind + gust', 'oblique wind'};
% modes: none, est (estimator), obs (observer, windless model), est+obs, est+obs_w (only D_omega),
%        exact (true wind), dexact (true disturbance, no wind), est_ini (initialized estimator)
modes = {{'none','est','obs','est+obs','est+obs_w','exact','dexact','est_ini'}, {'none','est','est+obs'}};
cases = cell(0,3);
for w = 1:2, for v = 1:3, for m = modes{w}, cases(end+1,:) = {w, s.laws{v}, m{1}}; end, end, end %#ok<SAGROW>
nc = size(cases,1); T = NaN(nc, 7);
parfor i = 1:nc
    c = cases(i,:); wind = winds{c{1}}; m = c{3};
    pert = struct('v_w', @(t, x) wind(t), 'L_dist', 1e-3, 'descomponer', false);
    C = config_duro(c{2}, P, s.G); C.mide_viento = strcmp(m, 'exact');
    o = struct('servo', s.servo, 'ruido', s.noise, 'seed', 1);
    if startsWith(m, 'est'), C.est_viento = true; C.vrel_solo = false; end
    if strcmp(m, 'est_ini'), C.vw_ini_n = 1; end
    ob = struct('O', struct('tras','acelerometro','escala','articulo','Dbar',s.Dbar,'S',s.sensors), 'S', s.sensors);
    switch m
        case 'obs',       o.obs = ob;
        case 'est+obs',   ob.usa = [1 1]; ob.vw_comun = true; o.obs = ob;
        case 'est+obs_w', ob.usa = [0 1]; ob.vw_comun = true; o.obs = ob;
        case 'dexact',    ob.usa = [1 1]; ob.oraculo = true;  o.obs = ob;
    end
    r = fila_metricas_euler(simular_duro(P, P, pert, C, s.ref, o), s.ref, P);
    T(i,:) = r([1 2 4 5 7 8 10]);
end
for w = 1:2
    fprintf('\n%s\n%-8s %-10s %11s %8s %9s %9s %11s %9s %8s\n', wn{w}, 'scheme', 'mode', 'cross [m]', 'imp [m]', ...
        'e_r [deg]', 'e [deg]', 'dtheta', 'dpsi', 'max');
    for i = find([cases{:,1}] == w)
        fprintf('PD-%-5s %-10s %11.3f %8.3f %9.2f %9.2f %11.2f %9.2f %8.1f\n', cases{i,2}, cases{i,3}, T(i,:));
    end
end
save(fullfile(s.results, 'unmeasured_wind.mat'), 'cases', 'T');
