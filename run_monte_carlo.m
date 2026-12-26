function R = run_monte_carlo(scenario, flights)
%RUN_MONTE_CARLO  Monte Carlo with perturbed plant and random wind, wind estimator active.
%   run_monte_carlo('strong')        wind U(0,4) + gust U(0,3) m/s; estimator with and without observer
%   run_monte_carlo('weak')          wind U(0,1) + gust U(0,0.5) m/s; estimator started at zero or initialized
%   run_monte_carlo(scenario, 1:3)   only the flights listed (default: 1:50)
%   R: 7 x 14 x numel(flights). Rows: open loop, then PD, SMC, CTA in both configurations.
%   Columns: see fila_metricas_euler (1: cross-track RMS [m], 2: impact deviation [m],
%   5: RMS pointing error [deg], 6: maximum pointing error [deg]).
%   The full run takes from tens of minutes to a few hours. The results of the article are in
%   resultados/monte_carlo_strong.mat and resultados/monte_carlo_weak.mat.
if nargin < 2, flights = 1:50; end
s = setup_simulation(); P = s.P; strong = strcmp(scenario, 'strong');
assert(strong || strcmp(scenario, 'weak'), 'scenario must be ''strong'' or ''weak''');
if strong, Umax = 4; Gmax = 3; else, Umax = 1; Gmax = 0.5; end
seed = 2026; rs = RandStream('mt19937ar', 'Seed', seed); D = cell(50,1);
f15 = {'CN_alpha','C_nd','Cmq','Cnr','Clp','Cld','C_D'}; f5 = {'m_c','Ix_c','Iy_c','x_cg_c','x_cp','x_alet'};
for i = 1:50                                                   % same draws in both scenarios
    d.fac = struct();
    for f = f15, d.fac.(f{1}) = 1 + 0.15*(2*rand(rs) - 1); end
    for f = f5,  d.fac.(f{1}) = 1 + 0.05*(2*rand(rs) - 1); end
    d.U = Umax*rand(rs); d.psi_w = 2*pi*rand(rs);
    d.Ag = Gmax*rand(rs); d.psi_g = 2*pi*rand(rs); d.tg = 0.3 + 2.7*rand(rs); D{i} = d;
end
R = NaN(7, 14, numel(flights));
parfor q = 1:numel(flights)
    i = flights(q); d = D{i}; Pp = P; fn = fieldnames(d.fac);
    for j = 1:numel(fn), Pp.(fn{j}) = P.(fn{j})*d.fac.(fn{j}); end
    vw = @(t) d.U*[cos(d.psi_w); sin(d.psi_w); 0] + d.Ag*[cos(d.psi_g); sin(d.psi_g); 0] ...
        *0.5*(1 - cos(2*pi*(t - d.tg)/0.5))*(t >= d.tg && t <= d.tg + 0.5);
    pert = struct('v_w', @(t, x) vw(t), 'descomponer', false); r = NaN(7, 14);
    m = metricas_duras(simular_duro(Pp, P, pert, config_duro('PD', P, s.G), s.ref, ...
        struct('cerrado', false, 'seed', seed + i)), s.ref, P.delta_max);
    r(1,1:2) = [m.rms_lat, m.dimp];
    Si = config_sensores(P, 'usa_acel', true, 'semilla', seed + i);
    for v = 1:3
        for c = 0:1
            C = config_duro(s.laws{v}, P, s.G); C.mide_viento = false; C.est_viento = true; C.vrel_solo = false; %#ok<PFBNS>
            o = struct('servo', s.servo, 'ruido', s.noise, 'seed', seed + i);
            if strong && c
                o.obs = struct('O', struct('tras','acelerometro','escala','articulo','Dbar',s.Dbar,'S',Si), 'S', Si, 'vw_comun', true);
            elseif ~strong
                C.vw_ini_n = c;
            end
            r(2*v + c, :) = fila_metricas_euler(simular_duro(Pp, P, pert, C, s.ref, o), s.ref, P);
        end
    end
    R(:,:,q) = r;
end
print_monte_carlo(R, strong);
save(fullfile(s.results, sprintf('monte_carlo_%s_new.mat', scenario)), 'R', 'flights');
end

function print_monte_carlo(R, strong)
if strong, cf = {'estimator', 'estimator + observer'}; else, cf = {'estimator from zero', 'estimator initialized'}; end
n = {'open loop'}; for v = {'PD','SMC','CTA'}, for c = 1:2, n{end+1} = ['PD-' v{1} ', ' cf{c}]; end, end %#ok<AGROW>
for f = 1:7
    x = squeeze(R(f,1,:));
    fprintf('%-30s cross-track RMS: mean %.3f, p95 %.3f, worst %.3f m, >1 m: %d | impact %.3f m | pointing %.2f (max %.1f) deg\n', n{f}, ...
        mean(x), prctile(x,95), max(x), sum(x > 1), mean(R(f,2,:)), mean(R(f,5,:)), max(R(f,6,:)));
end
end
