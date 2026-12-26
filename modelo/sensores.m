function [y, info] = sensores(t, x, dx, delta, P, S, rs)
%SENSORES  Modelo de sensores del cohete (solo infraestructura de simulacion).
%   [y, info] = sensores(t, x, dx, delta, P, S, rs)
%
%   Entradas
%     t      tiempo [s]. Llamar con t creciente, a la tasa mas rapida
%            (1 kHz con la S por defecto). Las filas mas lentas se retienen.
%     x      estado real 13x1 de la planta (se usan x(1:12))
%     dx     derivada real 13x1 (solo para el acelerometro opcional)
%     delta  deflexiones aplicadas 3x1 (solo para info.J del acelerometro)
%     P      parametros de la planta
%     S      config_sensores(P)
%     rs     memoria del sensor: [] la primera vez, luego info.rs
%            (contiene el RandStream, los valores retenidos, el estado
%            Gauss-Markov y el bufer para la latencia)
%   Salidas
%     y      p x 1 (13 con la S por defecto; +3 si S.usa_acel). Vale NaN en
%            las filas sin medicion (perdida de GNSS).
%     info   .rs (memoria actualizada), .valido (p x 1), .nueva (p x 1, true
%            si la fila tomo muestra nueva en esta llamada), .C, .y_limpia
%            (sin ruido, sesgo ni latencia) y, si S.usa_acel, .h_a, .J_a, .K_a
%
%   FORMA y = h(x) + J(x)u + K(x)d (+ sesgo + ruido; ademas hay muestreo,
%   retencion y latencia)
%   Modo 'seleccion' (por defecto): y = C x + b + n
%     h(x) = C x         (C de p x 12, x = [xi1; xi2; eta1; omega], ec. 9)
%     J(x) = 0           (sin paso directo de u)
%     K(x) = 0           (d no entra directamente en y. Entra a traves
%                         de la dinamica, por E, ec. 9)
%     C por defecto: [xi1 (GNSS); xi2 (GNSS Doppler); eta1 (AHRS);
%                     omega (giroscopo); -z_I (barometro)], 13x12.
%     El barometro admite un error de toma estatica opcional
%     dh = -S.baro_Kps*V^2/(2g), con V = |xi2|. Es un termino no lineal
%     adicional en h que esta apagado por defecto.
%   Acelerometro opcional (S.usa_acel = true), 3 filas extra:
%     y_a = sat_{+-16g}( R'(xi2_dot - G) + omega_dot x r_s + omega x (omega x r_s) ) + b_a + n_a
%     r_s = posicion de la IMU respecto al CG(t) en B = [x_CG(t) - S.x_imu; 0; 0]
%     Sustituyendo ecs. (2), (4) y (9), sin saturacion:
%       h_a(x) = R'(g_xi T_m + F_a) - [r_s]x f_omega + omega x (omega x r_s)
%       J_a(x) = R' B_xi - [r_s]x B_omega
%       K_a(x) = [R', -[r_s]x]           (d = [D_xi; D_omega])
%     F_a, B_xi, f_omega y B_omega son los nominales sin viento.
%     El acelerometro es la unica salida en la que d aparece directamente.
%     REVISAR: se desprecian los terminos de la migracion del CG respecto al
%     cuerpo durante el empuje (2 omega x r_s_dot + r_s_ddot). x_CG se mueve
%     unos 0.2 m en 0.05 s.

if isempty(rs), rs = iniciar(S, t, x); end
p_sel = size(S.C, 1);
z = S.C*x(1:12);                               % h(x) = C x
% error de toma estatica (opcional) en la fila de -z_I
if S.baro_Kps ~= 0
    fb = find(S.C(:,3) == -1 & sum(abs(S.C),2) == 1);
    z(fb) = z(fb) - S.baro_Kps*norm(x(4:6))^2/(2*P.g);
end

% bufer para la latencia
if ~isempty(rs.buf_t) && t <= rs.buf_t(end)   % misma t (o retroceso): se reemplaza la ultima
    rs.buf_t(end) = t; rs.buf_z(:, end) = z;
else
    rs.buf_t(end+1) = t; rs.buf_z(:, end+1) = z;
end
tmin = t - max(S.lat) - 0.2;
keep = rs.buf_t >= tmin; keep(max(1, find(keep, 1) - 1)) = true;
rs.buf_t = rs.buf_t(keep); rs.buf_z = rs.buf_z(:, keep);

nueva = false(p_sel, 1);
for i = 1:p_sel
    k = floor(t*S.fs(i) + 1e-9);               % indice de muestra de la fila i
    if k ~= rs.k(i)
        nueva(i) = true;
        dt_i = (k - rs.k(i))/S.fs(i);
        rs.k(i) = k;
        ts = k/S.fs(i);                        % instante de muestreo
        zi = interp_buf(rs.buf_t, rs.buf_z(i,:), ts - S.lat(i));   % latencia
        if S.tau(i) > 0                        % Gauss-Markov de primer orden
            a = exp(-dt_i/S.tau(i));
            rs.gm(i) = a*rs.gm(i) + S.sigma(i)*sqrt(1 - a^2)*randn(rs.stream);
            n = rs.gm(i);
        else
            n = S.sigma(i)*randn(rs.stream);
        end
        rs.y(i) = zi + S.bias(i) + n;
    end
end
y = rs.y;
valido = true(p_sel, 1);
if ~isempty(S.gnss_perdida) && t >= S.gnss_perdida(1) && t < S.gnss_perdida(2)
    valido(S.perdida) = false;
end
y(~valido) = NaN;

info.C = S.C; info.y_limpia = z;

%% --- acelerometro opcional
if S.usa_acel
    R = rotacion_312(x(7:9));
    omega = x(10:12);
    MI = masa_inercia(max(x(13), 0), 0, P);
    r_s = [MI.x_CG - S.x_imu; 0; 0];
    G = [0; 0; P.g];
    f_esp = R.'*(dx(4:6) - G) + cross(dx(10:12), r_s) + cross(omega, cross(omega, r_s));
    f_sat = max(-S.acel_sat, min(S.acel_sat, f_esp));
    k = floor(t*S.acel_fs + 1e-9);
    na = false(3,1);
    if k ~= rs.k_a
        rs.k_a = k; na(:) = true;
        rs.y_a = f_sat + S.acel_bias + S.acel_sig.*randn(rs.stream, 3, 1);
    end
    y = [y; rs.y_a]; valido = [valido; true(3,1)]; nueva = [nueva; na];
    info.f_especifica = f_esp; info.acel_saturado = any(abs(f_esp) > S.acel_sat);
    % terminos de y = h + J u + K d (modelo nominal sin viento)
    [~, a0] = dinamica_cohete(t, x, delta, P, []);
    rx = [0 -r_s(3) r_s(2); r_s(3) 0 -r_s(1); -r_s(2) r_s(1) 0];
    f0 = a0.f_omega;                            % sin L_dist (pert = [])
    info.h_a = R.'*(a0.g_xi*a0.T_m + a0.F_a) - rx*f0 + cross(omega, cross(omega, r_s));
    info.J_a = R.'*a0.B_xi - rx*a0.B_omega;
    info.K_a = [R.', -rx];
    info.delta_usada = a0.delta;
end

info.valido = valido; info.nueva = nueva;
info.rs = rs;
end

%% ------------------------------------------------------------------------
function rs = iniciar(S, t, x)
p = size(S.C, 1);
rs.stream = RandStream('mt19937ar', 'Seed', S.semilla);
rs.k   = -inf(p, 1);
rs.y   = nan(p, 1);
rs.gm  = S.sigma.*randn(rs.stream, p, 1).*(S.tau > 0);   % GM en estado estacionario
rs.buf_t = zeros(1, 0); rs.buf_z = zeros(p, 0);
rs.k_a = -inf; rs.y_a = nan(3, 1);
end

function v = interp_buf(tb, zb, tq)
if tq <= tb(1)
    v = zb(1);
elseif tq >= tb(end)
    v = zb(end);
else
    v = interp1(tb, zb, tq, 'linear');
end
end
