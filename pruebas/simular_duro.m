function S = simular_duro(Pp, Pc, pert, C, ref, opt)
%SIMULAR_DURO  Lazo cerrado con planta perturbada, servo fisico y ruido de sensores.
%   S = simular_duro(Pp, Pc, pert, C, ref, opt)
%     Pp   : parametros de la PLANTA (pueden estar perturbados, Monte Carlo)
%     Pc   : parametros del MODELO INTERNO del controlador (nominales)
%     pert : perturbaciones de la planta (v_w, D_omega, L_dist, ...)
%     C    : config_control(...) (C.mide_viento decide si el controlador ve v_w)
%     ref  : referencia nominal (referencia.m con los parametros nominales)
%     opt  : struct con campos opcionales
%       .cerrado (true)      false = lazo abierto (delta = 0)
%       .servo   ([])        struct(tau, rate, quant): servo de 1er orden por
%                            aleta FISICA (despues de la mezcla, ec. 15), con
%                            limite de velocidad y cuantizacion de la orden
%       .ruido   ([])        struct(sig_gyro, sig_ang, sig_pos, sig_vel, tau_nav[, sig_acc, fs]);
%                            usar ruido_controlador(P) (sale de modelo/config_sensores.m)
%       .seed    (1)         semilla del ruido
%       .x_ini, .t_ini, .t_fin  arranque/fin alternativos (como simular_lazo_cerrado)
%   No modifica la planta: el servo y el ruido son un envoltorio sobre
%   dinamica_cohete. Integracion: RK4 de paso fijo Ts/n_sub, igual que
%   simular_lazo_cerrado.m. El estado del servo (4 aletas) se integra en el RK4.
%
%   SUPUESTOS: el servo satura cada aleta fisica en
%   +-Pp.delta_max. La planta ademas satura las virtuales (no afecta:
%   |M delta_phys| <= delta_max si |delta_phys| <= delta_max, porque las filas de M suman <= 1).

if nargin < 6, opt = struct(); end
cerrado = campo(opt, 'cerrado', true);
servo   = campo(opt, 'servo', []);
ruido   = campo(opt, 'ruido', []);
seed    = campo(opt, 'seed', 1);
t_fin   = campo(opt, 't_fin', []);
obs     = campo(opt, 'obs', []);      % struct(O, S): observador de perturbaciones (opcional)
xo = []; rso = []; d_prev = zeros(3,1);

if isfield(opt, 'x_ini') && ~isempty(opt.x_ini)
    t0 = opt.t_ini; x0 = opt.x_ini(:);
else
    [t0, x0, Tp, Xp, t_riel] = fase_propulsion(Pp, pert);   % propulsion con la planta real
end

% Observador durante la propulsion (obs.inicio; por defecto 't_on' = al activarse
% el control). 'riel': desde la salida del riel; 'cero': desde el lanzamiento.
% Las aletas estan fijas (delta = 0) y el observador solo usa los sensores; el
% acelerometro esta saturado durante el empuje, asi que solo avanza la rotacion
% (giroscopo). El modelo del observador no conoce el viento (O.vw vacio) hasta t_on.
ini_obs = 't_on'; if ~isempty(obs) && isfield(obs, 'inicio'), ini_obs = obs.inicio; end
if ~isempty(obs) && cerrado && ~strcmp(ini_obs, 't_on') && exist('Tp', 'var')
    switch ini_obs
        case 'cero', ta = 0;
        case 'riel', ta = t_riel; if ~isfinite(ta), ta = 0; end
        otherwise, error('simular_duro: obs.inicio debe ser t_on, riel o cero');
    end
    [Tu, iu] = unique(Tp); Xu = Xp(iu,:);
    for tk = ta:C.Ts:(t0 - C.Ts/2)
        xk = interp1(Tu, Xu, tk).';
        dxk = dinamica_cohete(tk, xk, zeros(3,1), Pp, pert);
        [yo, io] = sensores(tk, xk, dxk, zeros(3,1), Pp, obs.S, rso); rso = io.rs;
        if isempty(xo)
            [~, xo] = observador(tk, yo, zeros(3,1), [], Pc, obs.O);
            % SUPUESTO: al arrancar, el observador conoce la posicion, la velocidad y el
            % agua (en el lanzamiento: estado inicial; a la salida del riel: propagado).
            xo.xi1 = xk(1:3); xo.xi2 = xk(4:6); xo.ma = xk(13);
        end
        [~, xo] = observador(tk, yo, zeros(3,1), xo, Pc, obs.O);
    end
    % Al activarse el control (fin del agua, el evento que lo activa) se conserva
    % solo la estimacion de rotacion (omega_hat, D_omega_hat); la traslacion se
    % reinicia como en el caso 't_on': agua = 0, posicion y velocidad nominales, D_xi = 0.
    r0 = ref.eval(t0); xo.xi1 = r0.xi; xo.xi2 = r0.dxi; xo.ma = 0; xo.Dxi = zeros(3,1);
end
pert_c = struct();
if C.mide_viento && isstruct(pert) && isfield(pert, 'v_w'), pert_c.v_w = pert.v_w; end

M15 = 0.25*[0 2 0 2; 2 0 2 0; 1 -1 -1 1];            % ec. (15): [de; dr; da] = M delta_phys
Mv  = M15([3 1 2], :);                               % [da; de; dr] = Mv delta_phys
dmax = Pp.delta_max;

Ts = C.Ts; dt = Ts/C.n_sub;
if isempty(t_fin), t_end = C.t_max; suelo = true; else, t_end = t_fin; suelo = false; end
Nmax = ceil((t_end - t0)/Ts) + 1;

rs = RandStream('mt19937ar', 'Seed', seed);
if ~isempty(ruido)
    % El ruido sale de config_sensores.m (ruido_controlador.m); el sensor de
    % navegacion debe muestrear a la tasa del controlador (un dato nuevo por muestra).
    if isfield(ruido, 'fs') && abs(ruido.fs*Ts - 1) > 1e-9
        error('simular_duro: el sensor de navegacion (%g Hz) no muestrea a 1/Ts = %g Hz', ruido.fs, 1/Ts);
    end
    a_nav = exp(-Ts/ruido.tau_nav);
    b_nav = sqrt(1 - a_nav^2);
    zp = ruido.sig_pos*randn(rs, 3, 1);              % Gauss-Markov estacionario
    zv = ruido.sig_vel*randn(rs, 3, 1);
end

L.t = NaN(Nmax,1); L.x = NaN(Nmax,13); L.dcmd = NaN(Nmax,3); L.d = NaN(Nmax,3);
L.dphys = NaN(Nmax,4); L.dphys_cmd = NaN(Nmax,4);
L.e_xi = NaN(Nmax,3); L.e_q = NaN(Nmax,1); L.e_r = NaN(Nmax,1);
L.alpha_t = NaN(Nmax,1); L.qbar = NaN(Nmax,1); L.alpha_td = NaN(Nmax,1);
L.n = NaN(Nmax,3); L.qr_d = NaN(Nmax,2);
L.vrel_ext = NaN(Nmax,3); L.vw_hat = NaN(Nmax,3); L.vrel_true = NaN(Nmax,3);
L.v = NaN(Nmax,3); L.x2 = NaN(Nmax,3); L.b = NaN(Nmax,3); L.dhat = NaN(Nmax,6);   % para estimar la perturbacion igualada rho = x2_dot - v

xc = estado_controlador();
dph = zeros(4,1);                                    % posicion de las aletas fisicas
t = t0; x = x0; p_imp = NaN(3,1); t_imp = NaN;
for k = 1:Nmax
    % --- medicion
    xm = x;
    if ~isempty(ruido)
        xm(10:12) = xm(10:12) + ruido.sig_gyro*randn(rs, 3, 1);
        xm(7:9)   = xm(7:9)   + ruido.sig_ang*randn(rs, 3, 1);
        zp = a_nav*zp + b_nav*ruido.sig_pos*randn(rs, 3, 1);
        zv = a_nav*zv + b_nav*ruido.sig_vel*randn(rs, 3, 1);
        xm(1:3) = xm(1:3) + zp; xm(4:6) = xm(4:6) + zv;
    end
    % --- control
    if cerrado
        dxm = dinamica_cohete(t, x, Mv*dph, Pp, pert);   % acelerometro (modo 'medida' y estimador de viento)
        acc_m = dxm(4:6);
        if ~isempty(ruido), acc_m = acc_m + campo(ruido, 'sig_acc', 0.05)*randn(rs, 3, 1); end   % SUPUESTO 0.05 m/s^2 rms
        if ~isempty(obs)
            % Observador de perturbaciones (observador/observador.m): solo usa las
            % salidas de los sensores (modelo/sensores.m), la deflexion ordenada y
            % el modelo nominal Pc. d_hat se rechaza en el control (C.dhat_xi, C.dhat_om).
            [yo, io] = sensores(t, x, dxm, Mv*dph, Pp, obs.S, rso); rso = io.rs;
            if isempty(xo)
                [~, xo] = observador(t, yo, d_prev, [], Pc, obs.O);
                % SUPUESTO: al activarse el control (fin del empuje) el observador
                % arranca con la posicion y velocidad del vuelo nominal en ese instante
                % (propagadas por el modelo durante el riel y el empuje) y D_hat = 0.
                r0 = ref.eval(t); xo.xi1 = r0.xi; xo.xi2 = r0.dxi; xo.ma = 0;
            end
            Oo = obs.O;
            if isfield(obs, 'vw_comun') && obs.vw_comun && isfield(xc, 'vw_hat'), Oo.vw = xc.vw_hat; end
            [dh, xo] = observador(t, yo, d_prev, xo, Pc, Oo);
            % Diagnostico (obs.oraculo = true): se reemplaza d_hat por la perturbacion
            % VERDADERA de la ec. (8) (observador perfecto). Solo para pruebas.
            if isfield(obs, 'oraculo') && obs.oraculo
                pd = pert; pd.descomponer = true; pd.P_modelo = Pc;   % d respecto al modelo NOMINAL del controlador
                [~, ad] = dinamica_cohete(t, x, Mv*dph, Pp, pd); dh = ad.d_true;
            end
            C.dhat_xi = dh(1:3); C.dhat_om = dh(4:6);
            % diagnostico: rechazar solo una parte (obs.usa = [traslacion, rotacion])
            if isfield(obs, 'usa') && ~obs.usa(1), C.dhat_xi = zeros(3,1); end
            if isfield(obs, 'usa') && ~obs.usa(2), C.dhat_om = zeros(3,1); end
            L.dhat(k,:) = dh.';
        end
        [dcmd, xc, sc] = controlador(t, xm, xc, ref, Pc, pert_c, C, acc_m);
        d_prev = dcmd;
    else
        dcmd = zeros(3,1); sc = [];
    end
    % --- servo
    if isempty(servo)
        dph_cmd = mezcla_aletas(dcmd);
        dv = dcmd;
    else
        dph_cmd = mezcla_aletas(dcmd);
        dph_cmd = servo.quant*round(dph_cmd/servo.quant);         % cuantizacion
        dph_cmd = max(-dmax, min(dmax, dph_cmd));                 % tope mecanico
        dv = Mv*dph;
    end
    % --- registro (magnitudes REALES)
    [~, a] = dinamica_cohete(t, x, dv, Pp, pert);
    r = ref.eval(t);
    L.t(k) = t; L.x(k,:) = x.'; L.dcmd(k,:) = dcmd.'; L.d(k,:) = a.delta.';
    L.dphys(k,:) = dph.'; L.dphys_cmd(k,:) = dph_cmd.';
    L.e_xi(k,:) = (x(1:3) - r.xi).'; L.alpha_t(k) = a.alpha_t; L.qbar(k) = a.qbar;
    if cerrado
        nB = a.R.'*sc.n;                                % error de apuntado REAL (ec. 28-29)
        L.e_q(k) = nB(3); L.e_r(k) = -nB(2); L.alpha_td(k) = sc.alpha_td;
        L.v(k,:) = sc.v.'; L.x2(k,:) = [xm(10), sc.eps_q, sc.eps_r]; L.b(k,:) = sc.b.';
        L.n(k,:) = sc.n.'; L.qr_d(k,:) = [sc.q_d, sc.r_d];   % referencia del lazo interno (diagnostico)
        if isfield(sc, 'vrel_ext'),L.vrel_ext(k,:) = sc.vrel_ext.'; L.vw_hat(k,:) = sc.vw_hat.'; L.vrel_true(k,:) = a.v_rel_I.'; end
    end
    if t >= t_end - 1e-12, break; end
    % --- planta + servo: RK4 de paso fijo
    x_prev = x;
    for j = 1:C.n_sub
        if isempty(servo)
            x = rk4(@(tt, xx) dinamica_cohete(tt, xx, dv, Pp, pert), t, x, dt);
        else
            fa = @(tt, xa) [dinamica_cohete(tt, xa(1:13), Mv*xa(14:17), Pp, pert); ...
                            max(-servo.rate, min(servo.rate, (dph_cmd - xa(14:17))/servo.tau))];
            xa = rk4(fa, t, [x; dph], dt);
            x = xa(1:13); dph = xa(14:17);
        end
        x(13) = 0;                                   % fase balistica: sin agua
        t = t0 + ((k-1)*C.n_sub + j)*dt;
    end
    if isempty(servo), dph = mezcla_aletas(dcmd); end   % sin servo: aletas = orden (para el registro)
    if any(~isfinite(x)), break; end
    if suelo && x_prev(3) < 0 && x(3) >= 0 && t > t0 + 0.2
        s = -x_prev(3)/(x(3) - x_prev(3));
        p_imp = x_prev(1:3) + s*(x(1:3) - x_prev(1:3)); t_imp = t - Ts + s*Ts;
        break
    end
end
kk = ~isnan(L.t);
fn = fieldnames(L);
for i = 1:numel(fn), L.(fn{i}) = L.(fn{i})(kk,:); end
S = L; S.t_on = t0; S.p_imp = p_imp; S.t_imp = t_imp; S.variante = C.variante; S.cerrado = cerrado;
end

function v = campo(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end

function x = rk4(f, t, x, h)
k1 = f(t, x); k2 = f(t + h/2, x + h/2*k1); k3 = f(t + h/2, x + h/2*k2); k4 = f(t + h, x + h*k3);
x = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
end
