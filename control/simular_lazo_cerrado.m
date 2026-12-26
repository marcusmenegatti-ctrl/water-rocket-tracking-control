function S = simular_lazo_cerrado(P, pert, C, ref, cerrado, x_ini, t_ini, t_fin)
%SIMULAR_LAZO_CERRADO  Simulacion muestreada planta + control en cascada.
%   S = simular_lazo_cerrado(P, pert, C, ref, cerrado)
%   S = simular_lazo_cerrado(P, pert, C, ref, cerrado, x_ini, t_ini, t_fin)
%     cerrado = false -> lazo abierto (delta = 0) con el mismo integrador.
%     x_ini, t_ini    -> estado y tiempo de arranque (si se omiten, se
%                        integra la propulsion con fase_propulsion y el
%                        control se activa al terminar el agua).
%     t_fin           -> tiempo final (si se omite, termina en el suelo).
%
%   Integracion (justificacion): el controlador es de tiempo discreto
%   (Ts = C.Ts) con retencion de orden cero. Sus estados (Levant, CTA,
%   sigma_p) se actualizan con Euler al mismo Ts. La planta se integra con
%   RK4 de paso fijo dt = Ts/n_sub alineado con las muestras. Asi delta es
%   constante dentro de cada paso RK4 y el RK4 conserva su orden. Los
%   terminos sign(.) no afectan al integrador, porque solo cambian en las
%   muestras. Si C.tau_servo > 0, la deflexion aplicada es un estado mas
%   del RK4: delta_dot = (delta_cmd - delta)/tau.

if nargin < 5 || isempty(cerrado), cerrado = true; end
if nargin < 8, t_fin = []; end

if nargin < 6 || isempty(x_ini)
    [t0, x0, Tp, Xp] = fase_propulsion(P, pert);
else
    t0 = t_ini; x0 = x_ini(:); Tp = t0; Xp = x0.';
end

% Modelo interno del controlador (incertidumbre parametrica)
Pc = P;
fn = fieldnames(C.factores);
for k = 1:numel(fn), Pc.(fn{k}) = P.(fn{k})*C.factores.(fn{k}); end
pert_c = struct();
if C.mide_viento && isstruct(pert) && isfield(pert, 'v_w'), pert_c.v_w = pert.v_w; end

Ts = C.Ts; dt = Ts/C.n_sub;
if isempty(t_fin), t_end = C.t_max; suelo = true; else, t_end = t_fin; suelo = false; end
Nmax = ceil((t_end - t0)/Ts) + 1;

% registros
L.t = NaN(Nmax,1); L.x = NaN(Nmax,13);
L.dcmd = NaN(Nmax,3); L.d = NaN(Nmax,3);
L.e_xi = NaN(Nmax,3); L.e_q = NaN(Nmax,1); L.e_r = NaN(Nmax,1);
L.eps_q = NaN(Nmax,1); L.eps_r = NaN(Nmax,1); L.q_d = NaN(Nmax,1); L.r_d = NaN(Nmax,1);
L.alpha_t = NaN(Nmax,1); L.alpha_td = NaN(Nmax,1); L.alpha_td_ss = NaN(Nmax,1);
L.qbar = NaN(Nmax,1); L.V = NaN(Nmax,1); L.n = NaN(Nmax,3); L.b = NaN(Nmax,3);
L.sigma_p = NaN(Nmax,1); L.eta = NaN(Nmax,3); L.s = NaN(Nmax,3);
L.ndot = NaN(Nmax,3); L.qd_dot = NaN(Nmax,1); L.rd_dot = NaN(Nmax,1); L.w = NaN(Nmax,3);

xc = estado_controlador();
d_act = zeros(3,1);                       % deflexion aplicada (servo)
t = t0; x = x0; k_imp = NaN; p_imp = NaN(3,1); t_imp = NaN;
for k = 1:Nmax
    % --- muestra del controlador
    if cerrado
        dxm = dinamica_cohete(t, x, d_act, P, pert);      % "acelerometro": xi2_dot real en t_k
        [dcmd, xc, sc] = controlador(t, x, xc, ref, Pc, pert_c, C, dxm(4:6));
    else
        dcmd = zeros(3,1); sc = [];
    end
    if C.tau_servo <= 0, d_act = dcmd; end

    % --- registro en t_k
    [~, a] = dinamica_cohete(t, x, d_act, P, pert);
    L.t(k) = t; L.x(k,:) = x.'; L.dcmd(k,:) = dcmd.'; L.d(k,:) = a.delta.';
    L.alpha_t(k) = a.alpha_t; L.qbar(k) = a.qbar; L.V(k) = a.V;
    r = ref.eval(t);
    L.e_xi(k,:) = (x(1:3) - r.xi).';
    if cerrado
        L.e_q(k) = sc.e_q; L.e_r(k) = sc.e_r; L.eps_q(k) = sc.eps_q; L.eps_r(k) = sc.eps_r;
        L.q_d(k) = sc.q_d; L.r_d(k) = sc.r_d; L.alpha_td(k) = sc.alpha_td;
        L.alpha_td_ss(k) = sc.alpha_td_sin_sat; L.n(k,:) = sc.n.'; L.b(k,:) = sc.b.';
        L.sigma_p(k) = xc.sigma_p; L.eta(k,:) = xc.eta.'; L.s(k,:) = sc.s.';
        L.ndot(k,:) = sc.ndot.'; L.qd_dot(k) = sc.qd_dot; L.rd_dot(k) = sc.rd_dot; L.w(k,:) = sc.w.';
    end
    if t >= t_end - 1e-12, break; end

    % --- planta: RK4 de paso fijo durante Ts
    x_prev = x;
    for j = 1:C.n_sub
        if C.tau_servo > 0
            xa = [x; d_act];
            fa = @(tt, xx) [dinamica_cohete(tt, xx(1:13), xx(14:16), P, pert); ...
                            (dcmd - xx(14:16))/C.tau_servo];
            xa = rk4(fa, t, xa, dt);
            x = xa(1:13); d_act = xa(14:16);
        else
            x = rk4(@(tt, xx) dinamica_cohete(tt, xx, d_act, P, pert), t, x, dt);
        end
        x(13) = 0;                        % sin agua en la fase balistica
        t = t0 + ((k-1)*C.n_sub + j)*dt;
    end
    if any(~isfinite(x)), warning('simular_lazo_cerrado: estado no finito en t = %.4f', t); break; end

    % --- suelo (z_I cruza 0 bajando)
    if suelo && x_prev(3) < 0 && x(3) >= 0 && t > t0 + 0.2
        s = -x_prev(3)/(x(3) - x_prev(3));
        p_imp = x_prev(1:3) + s*(x(1:3) - x_prev(1:3));
        t_imp = t - Ts + s*Ts; k_imp = k;
        break
    end
end
kk = ~isnan(L.t);
fn = fieldnames(L);
for i = 1:numel(fn), L.(fn{i}) = L.(fn{i})(kk,:); end
S = L;
S.t_on = t0; S.Tp = Tp; S.Xp = Xp;
S.t_imp = t_imp; S.p_imp = p_imp; S.k_imp = k_imp;
S.variante = C.variante; S.cerrado = cerrado; S.C = C;
end

function x = rk4(f, t, x, h)
k1 = f(t, x);
k2 = f(t + h/2, x + h/2*k1);
k3 = f(t + h/2, x + h/2*k2);
k4 = f(t + h, x + h*k3);
x = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
end
