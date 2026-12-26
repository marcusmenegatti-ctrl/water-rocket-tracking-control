function R = prueba_signos(P, ref, variantes, t_prueba, eps_deg, T_sim)
%PRUEBA_SIGNOS  Comprueba que cada canal corrige en la direccion correcta.
%   R = prueba_signos(P, ref, variantes, t_prueba, eps_deg, T_sim)
%   Parte del estado nominal en t_prueba con omega = 0 (para aislar el
%   error de apuntado) y fija n en I (se omite el lazo externo, n_dot = 0):
%     Cabeceo : n por ENCIMA de la nariz, n_B = [cos e; 0; -sin e]
%               -> e_q = n3 < 0; el articulo pide q > 0 (texto ec. 29).
%     Guinada : n a la DERECHA, n_B = [cos e; sin e; 0]
%               -> e_r = -n2 < 0; el articulo pide r > 0.
%     Alabeo  : n = X_B y p(0) = 3 rad/s -> se pide p -> 0 (p_dot < 0).
%   Criterios (todos deben cumplirse):
%     1) signo: q_dot(0+) > 0, r_dot(0+) > 0, p_dot(0+) < 0 (primera
%        muestra, planta con la delta ordenada);
%     2) cabeceo y guinada (omega = 0): b*delta en la direccion pedida,
%        b_q delta_e > 0 y b_r delta_r > 0 (de ahi el signo de delta segun
%        la planta: delta_e < 0 porque b_q < 0, delta_r > 0 porque b_r > 0).
%        En alabeo no aplica (NaN): ver comentario en el codigo;
%     3) |error(T_sim)| < 10% del inicial, sin crecer al principio.

if nargin < 4 || isempty(t_prueba), t_prueba = 0.8; end
if nargin < 5 || isempty(eps_deg),  eps_deg = 2;    end
if nargin < 6 || isempty(T_sim),    T_sim = 0.5;    end

[~, k0] = min(abs(ref.t - t_prueba));
t0 = ref.t(k0); xn = ref.X(k0,:).';
Rm = rotacion_312(xn(7:9));
e = deg2rad(eps_deg);
pert = struct('v_w', zeros(3,1));

casos = struct('nombre', {'cabeceo', 'guinada', 'alabeo'}, ...
    'nB', {[cos(e); 0; -sin(e)], [cos(e); sin(e); 0], [1; 0; 0]}, ...
    'omega', {[0;0;0], [0;0;0], [3;0;0]}, 'canal', {2, 3, 1}, ...
    'signo_tasa', {+1, +1, -1});

R = struct();
for iv = 1:numel(variantes)
    C = config_control(variantes{iv}, P);
    for ic = 1:numel(casos)
        cs = casos(ic);
        x0 = xn; x0(10:12) = cs.omega;
        C.n_fijo = Rm*cs.nB;
        S = simular_lazo_cerrado(P, pert, C, ref, true, x0, t0, t0 + T_sim);
        ch = cs.canal;
        % 1) signo de la aceleracion angular en la primera muestra
        dx = dinamica_cohete(S.t(1), S.x(1,:).', S.d(1,:).', P, pert);
        dx0 = dinamica_cohete(S.t(1), S.x(1,:).', zeros(3,1), P, pert);
        tasa_dot = dx(9+ch);
        b_delta = dx(9+ch) - dx0(9+ch);          % = b * delta (efecto de la aleta)
        switch ch
            case 1, err = S.x(:,10);             % p
            case 2, err = S.e_q;
            case 3, err = S.e_r;
        end
        ok_signo = sign(tasa_dot) == cs.signo_tasa;
        if ch == 1
            % Alabeo: con p0 = 3 rad/s, el amortiguamiento natural (C_lp) ya
            % da p_dot < 0 y la ley linealizante puede cancelar parte de el
            % (b_p delta_a > 0 es legitimo). El criterio de b*delta no aplica.
            ok_bd = NaN;
        else
            ok_bd = double(sign(b_delta) == cs.signo_tasa);
        end
        k20 = min(numel(err), 21);
        ok_conv  = abs(err(end)) < 0.1*abs(err(1)) && max(abs(err(1:k20))) <= 1.001*abs(err(1));
        r = struct('variante', C.variante, 'canal', cs.nombre, 'err0', err(1), ...
            'err_fin', err(end), 'delta0_deg', rad2deg(S.d(1,ch)), 'b', S.b(1,ch), ...
            'tasa_dot0', tasa_dot, 'b_delta0', b_delta, ...
            'ok_signo', ok_signo, 'ok_bdelta', ok_bd, 'ok_conv', ok_conv, 'S', S);
        R.(C.variante).(cs.nombre) = r;
    end
end
end
