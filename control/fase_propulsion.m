function [t_on, x_on, T, X, t_riel] = fase_propulsion(P, pert)
%FASE_PROPULSION  Riel + empuje con delta = 0, hasta el fin del agua.
%   [t_on, x_on, T, X, t_riel] = fase_propulsion(P, pert)
%   Segun la seccion III (paso 3), la fase de propulsion (~0.05 s, qbar
%   pequeno) es condicion inicial del control: aqui delta = 0 y el control
%   se activa en t_on = fin del agua (evento 1 de eventos_cohete).
%   Integrador: ode45, RelTol 1e-10, AbsTol 1e-11, con reinicio en los
%   eventos (igual que sim_lazo_abierto.m). x_on(13) = 0 exacto.

f = @(t, x) dinamica_cohete(t, x, zeros(3,1), P, pert);
x0 = estado_inicial(P);
activos = [true, P.usa_riel, false];
T = 0; X = x0.'; t0 = 0; t_riel = NaN; t_on = NaN; x_on = [];
while true
    opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-11, 'MaxStep', 2e-3, ...
                  'Events', @(t, x) eventos_cohete(t, x, P, activos));
    [tt, xx, te, xe, ie] = ode45(f, [t0 1], x0, opts);
    T = [T; tt(2:end)]; X = [X; xx(2:end,:)]; %#ok<AGROW>
    if isempty(ie), error('fase_propulsion: no se detecto el fin del agua'); end
    t0 = tt(end); x0 = xx(end,:).';
    fin = false;
    for k = 1:numel(ie)
        switch ie(k)
            case 1
                t_on = te(k); x_on = xe(k,:).'; x_on(13) = 0; fin = true;
            case 2
                t_riel = te(k); activos(2) = false;
        end
    end
    if fin, break; end
end
X(end,13) = 0;
end
