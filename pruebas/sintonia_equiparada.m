function [G, T] = sintonia_equiparada(P, ref, t_prueba, eps_deg)
%SINTONIA_EQUIPARADA  Ajusta PD, SMC, SMC-capa y CTA al mismo tiempo de subida.
%   [G, T] = sintonia_equiparada(P, ref, t_prueba, eps_deg)
%   Prueba: estado nominal en t_prueba (~1 s) con omega = 0, n fija eps_deg
%   por encima de la nariz (escalon en e_q), sin servo ni ruido, 0.6 s.
%   Tiempo de subida: del 10% al 90% de la correccion de e_q.
%   Objetivo: el tiempo de subida del PD por defecto (w_n = 20 rad/s, zeta = 0.9),
%   que no se toca. Se ajusta un solo parametro por variante, en cabeceo
%   y guinada por igual (el alabeo no se toca):
%     SMC y SMC-capa: lambda (polo de la superficie); k_delta fijo (2 deg).
%     CTA: L (escala todas las ganancias de Torres-Gonzalez, k_i(L)).
%   Busqueda: biseccion en escala logaritmica hasta el 2% del objetivo.
if nargin < 3, t_prueba = 1.0; end
if nargin < 4, eps_deg = 2; end
[~, k0] = min(abs(ref.t - t_prueba));
t0 = ref.t(k0); x0 = ref.X(k0,:).'; x0(10:12) = 0;
R = rotacion_312(x0(7:9)); e = deg2rad(eps_deg);
nfix = R*[cos(e); 0; -sin(e)];
pert0 = struct('v_w', zeros(3,1));

tsub = @(C) tiempo_subida(P, pert0, C, ref, x0, t0, nfix);
C = config_duro('PD', P, []);
[tr_obj, ov_pd] = tsub(C);
G.PD = struct('k1', C.pd.k1(2), 'k2', C.pd.k2(2), 'tr', tr_obj, 'sobrepaso', ov_pd);
T = {'PD', sprintf('k1 = %.0f 1/s^2, k2 = %.1f 1/s (w_n = 20, zeta = 0.9)', C.pd.k1(2), C.pd.k2(2)), tr_obj, ov_pd};

var = {'SMC', 'SMC-capa', 'CTA'};
rango = {[1 200], [1 200], [0.05 2000]};
for iv = 1:3
    lo = log(rango{iv}(1)); hi = log(rango{iv}(2));
    for it = 1:25
        mid = (lo + hi)/2;
        Cv = config_duro(var{iv}, P, []);
        Cv = aplicar(Cv, var{iv}, exp(mid));
        tr = tsub(Cv);
        if tr > tr_obj, lo = mid; else, hi = mid; end     % tr decrece con el parametro
        if abs(tr - tr_obj)/tr_obj < 0.02, break; end
    end
    val = exp(mid);
    Cv = aplicar(config_duro(var{iv}, P, []), var{iv}, val);
    [tr, ov] = tsub(Cv);
    nom = matlab.lang.makeValidName(var{iv});
    switch var{iv}
        case {'SMC', 'SMC-capa'}
            G.(nom) = struct('lambda', val, 'tr', tr, 'sobrepaso', ov);
            T(end+1,:) = {var{iv}, sprintf('lambda = %.2f 1/s, k_delta = 2 deg%s', val, ...
                ternario(strcmp(var{iv}, 'SMC-capa'), ', phi = 0.1 rad/s', '')), tr, ov}; %#ok<AGROW>
        case 'CTA'
            G.(nom) = struct('L', val, 'tr', tr, 'sobrepaso', ov);
            T(end+1,:) = {var{iv}, sprintf('L = %.2f rad/s^3 (k1 = %.1f, k2 = %.1f, k3 = %.1f, k4 = %.1f)', val, ...
                25*val^(2/3), 15*sqrt(val), 2.3*val, 1.1*val), tr, ov}; %#ok<AGROW>
    end
end
G.tr_objetivo = tr_obj;
end

function Cv = aplicar(Cv, v, val)
switch v
    case {'SMC', 'SMC-capa'}, Cv.smc.lambda(2:3) = val;
    case 'CTA'
        Cv.cta.L(2:3) = val;
        Cv.cta.k1 = Cv.cta.kfac(1)*Cv.cta.L.^(2/3); Cv.cta.k2 = Cv.cta.kfac(2)*Cv.cta.L.^(1/2);
        Cv.cta.k3 = Cv.cta.kfac(3)*Cv.cta.L;        Cv.cta.k4 = Cv.cta.kfac(4)*Cv.cta.L;
end
end

function [tr, ov] = tiempo_subida(P, pert0, C, ref, x0, t0, nfix)
C.n_fijo = nfix;
S = simular_lazo_cerrado(P, pert0, C, ref, true, x0, t0, t0 + 0.6);
e = S.e_q; e0 = e(1); t = S.t - S.t(1);
i10 = find(abs(e) <= 0.9*abs(e0), 1);
i90 = find(abs(e) <= 0.1*abs(e0), 1);
if isempty(i10) || isempty(i90), tr = Inf; else, tr = t(i90) - t(i10); end
ov = 100*max(0, max(sign(e0)*(-e)))/abs(e0);      % sobrepaso en % (cruce al otro lado)
end

function r = ternario(c, a, b)
if c, r = a; else, r = b; end
end
