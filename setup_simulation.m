function s = setup_simulation()
%SETUP_SIMULATION  Paths, rocket parameters, gains and common test conditions.
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root,'params'), fullfile(root,'modelo'), fullfile(root,'control'), ...
        fullfile(root,'observador'), fullfile(root,'pruebas'));
s.results = fullfile(root, 'resultados');
s.P = params_supuestos(params_cohete());                       % rocket parameters (Table 2)
s.ref = referencia(s.P);                                       % reference: nominal ballistic flight
L = load(fullfile(s.results,'duras_sintonia_v2.mat'), 'G');  s.G = L.G;        % matched tuning
L = load(fullfile(s.results,'obs_dbar_v2.mat'), 'Dbar');     s.Dbar = L.Dbar;  % observer bounds
s.servo = struct('tau', 0.025, 'rate', deg2rad(300), 'quant', deg2rad(0.1));
s.noise = ruido_controlador(s.P);                              % sensor noise seen by the controller
s.sensors = config_sensores(s.P, 'usa_acel', true);            % sensor set seen by the observer
s.laws = {'PD', 'SMC', 'CTA'};
% 1 m/s crosswind (east) plus a 1-cos gust of 1 m/s between 1.0 and 1.5 s
s.wind = @(t) [0;1;0] + [0;1;0]*0.5*(1 - cos(2*pi*(t - 1)/0.5))*(t >= 1 && t <= 1.5);
end
