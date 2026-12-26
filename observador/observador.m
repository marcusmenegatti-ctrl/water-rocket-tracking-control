function [d_hat, xo] = observador(t, y, u, xo, Pmod, O)
%OBSERVADOR  Observador de perturbaciones por modos deslizantes (Rios, Gonzalez-Sierra y Dzul, 2017).
%   [d_hat, xo] = observador(t, y, u, xo, Pmod, O)
%   Implementa el SMO de la Sec. 4.1 del articulo (ecs. 4, 6, 9 y Teorema 1):
%   un diferenciador de Levant de 2o orden, no recursivo, usado como observador
%   de estado extendido por canal escalar. Para y = x1:
%     xh1_dot = xh2 + k1 [e]^(2/3)
%     xh2_dot = (entrada conocida) + xh3 + k2 [e]^(1/3)        e = y - xh1
%     xh3_dot = k3 [e]^0                                       xh3 -> d (ec. 6)
%   y su version de 2 estados (Levant de 1er orden) cuando se mide x2:
%     xh1_dot = (entrada conocida) + xh2 + k1 [e]^(1/2),  xh2_dot = k2 [e]^0.
%
%   Canales (d = [D_xi; D_omega], ec. 8):
%     Traslacion, 3 ejes en I:
%       O.tras = 'posicion'  : y = xi1 (GNSS), estados [xi1; xi2; D_xi] (fiel al articulo)
%       O.tras = 'velocidad' : y = xi2 (GNSS Doppler), estados [xi2; D_xi]; xi1 se predice
%       O.tras = 'acelerometro' (decision de los autores): D_xi se reconstruye con el
%                acelerometro (grado relativo 0, filas 14-16 de y, S.usa_acel = true)
%                y un filtro de 1er orden (O.tau_acel, SUPUESTO 0.02 s); la velocidad
%                GNSS solo corrige xi2_hat. Ver el caso 'acelerometro' abajo.
%       Entrada conocida: g_xi T_m + F_a + G + B_xi delta del modelo nominal,
%       evaluada con xi2_hat, la actitud medida y omega_hat (dinamica_cohete
%       con Pmod y pert = [], es decir, sin viento).
%     Rotacion, 3 ejes en B: y = omega (giroscopo), estados [omega; D_omega],
%       entrada conocida f_omega + B_omega delta (mismo modelo nominal).
%
%   Ganancias (O.escala; Dbar = cota de |d_dot| por canal, O.Dbar 6x1):
%     3 estados, 'levant' (POR DEFECTO, si O.escala falta o esta vacio):
%         k = [3 Dbar^(1/3), 1.5*sqrt(3) Dbar^(2/3), 1.1 Dbar],  1.5*sqrt(3) = 2.598
%       Derivacion (Levant 2003, Int. J. Control 76(9-10), p. 933 y Prop. 4,
%       p. 932). Levant da 3 L^(1/3), 1.5 L^(1/2) y 1.1 L para la forma RECURSIVA:
%         v0 = -3 L^(1/3) [z0 - f]^(2/3) + z1,           z0_dot = v0
%         v1 = -1.5 L^(1/2) [z1 - v0]^(1/2) + z2,        z1_dot = v1
%         z2_dot = -1.1 L sign(z2 - v1)
%       Con e = f - z0 se tiene z1 - v0 = -3 L^(1/3) [e]^(2/3), luego
%       [z1 - v0]^(1/2) = -sqrt(3) L^(1/6) [e]^(1/3) y sign(z2 - v1) = -sign(e).
%       En la forma NO recursiva de (9a)-(9c) y del Teorema 1 de Rios et al. (2017)
%       el termino intermedio es, por tanto, 1.5 sqrt(3) L^(2/3) [e]^(1/3).
%       Esto coincide con el escalamiento homogeneo (e_i = c e~_i: k1 ~ c^(1/3),
%       k2 ~ c^(2/3), k3 ~ c), y las unidades cuadran (k2 [e]^(1/3) en m/s^2
%       con e en m y Dbar en m/s^3).
%     Otras escalas (solo para comparacion; no se usan en los resultados):
%     3 estados, 'articulo' : k = [3 Dbar^(1/3), 1.5 Dbar^(1/2), 1.1 Dbar]
%     3 estados, 'levant_nr': k = [3 Dbar^(1/3), 1.5 Dbar^(2/3), 1.1 Dbar]
%     2 estados (todas las escalas): k = [1.5 Dbar^(1/2), 1.1 Dbar]. Aqui la
%       forma recursiva y la no recursiva coinciden (solo hay un termino de
%       inyeccion antes del integrador), asi que O.escala no afecta a los canales
%       de 2 estados ('velocidad', 'acelerometro' y la rotacion).
%
%   Mediciones lentas (GNSS a 10 Hz, latencia de 50 ms, retenidas, NaN en la perdida):
%     La muestra retenida y_k mide el estado en t_m = t_k - lat, donde t_k es el
%     ultimo instante de muestreo (O.S.fs, O.S.lat). La innovacion en t se
%     calcula adelantando la medicion con la parte de PREDICCION del observador:
%       e(t) = y_k + [A(t) - A(t_m)] - xh(t),   A(t) = integral de la derivada sin inyeccion
%     Asi e no se queda "congelada" durante la retencion: las correcciones hechas
%     despues de t_m se reflejan en xh(t) y no en A, y no hay acumulacion de error.
%     Si la fila vale NaN (sin GNSS), no hay inyeccion (solo prediccion).
%   Integracion: Euler explicito al paso de llamada (1 kHz), como el
%   diferenciador discreto de Levant.
%   Solo usa y, u, t, Pmod y O (que incluye O.S). Nunca el estado real, d_true ni v_w.

%% --- inicializacion
if isempty(xo)
    x0 = estado_inicial(Pmod);
    xo.t = t; xo.xi1 = x0(1:3); xo.xi2 = x0(4:6); xo.Dxi = zeros(3,1);
    xo.om = zeros(3,1); xo.Dom = zeros(3,1); xo.ma = x0(13);
    xo.eta = x0(7:9);
    xo.A1 = zeros(3,1); xo.A2 = zeros(3,1);           % acumuladores de prediccion
    xo.bt = t; xo.bA1 = zeros(3,1); xo.bA2 = zeros(3,1);   % bufer (t, A1, A2)
    g = ganancias(O);
    xo.g = g;
    if all(isfinite(y(10:12))), xo.om = y(10:12); end
    d_hat = [xo.Dxi; xo.Dom];
    return
end
g = xo.g;
dt = t - xo.t;
if dt <= 0, d_hat = [xo.Dxi; xo.Dom]; return; end

%% --- mediciones rapidas (1 kHz)
if all(isfinite(y(7:9))), xo.eta = y(7:9); end         % actitud medida (AHRS)
yom = y(10:12);
u = max(-Pmod.delta_max, min(Pmod.delta_max, u(:)));   % misma saturacion que la planta

%% --- modelo nominal en el estado estimado (sin viento)
xh = [xo.xi1; xo.xi2; xo.eta; xo.om; xo.ma];
% Modelo nominal: sin viento, o con la estimacion del viento O.vw (camino 1:
% mismo modelo que el controlador, de modo que d_hat sea solo el residuo).
pertO = [];
if isfield(O, 'vw') && ~isempty(O.vw), pertO = struct('v_w', O.vw(:), 'descomponer', false); end
dxh = dinamica_cohete(t, xh, u, Pmod, pertO);
acc = dxh(4:6);                 % g_xi T_m + F_a + G + B_xi delta (nominal)
omd = dxh(10:12);               % f_omega + B_omega delta (nominal)

%% --- rotacion: canal de 2 estados por eje, y = omega
if all(isfinite(yom))
    e = yom - xo.om;
    inj1 = g.r1.*sqrt(abs(e)).*sign(e); inj2 = g.r2.*sign(e);
else
    inj1 = 0; inj2 = 0;
end
om_new  = xo.om + dt*(omd + xo.Dom + inj1);
Dom_new = xo.Dom + dt*inj2;

%% --- traslacion
% muestra GNSS vigente y su instante de medicion
switch O.tras
    case 'posicion',  filas = 1:3;
    case {'velocidad', 'acelerometro'}, filas = 4:6;
end
yg = y(filas);
valida = all(isfinite(yg));
if valida
    fs = O.S.fs(filas(1)); lat = O.S.lat(filas(1));
    tm = floor(t*fs + 1e-9)/fs - lat;                    % instante que mide la muestra retenida
    [A1m, A2m] = buscar(xo, tm);
end
switch O.tras
    case 'posicion'
        if valida
            e = yg + (xo.A1 - A1m) - xo.xi1;
            i1 = g.t1.*abs(e).^(2/3).*sign(e); i2 = g.t2.*abs(e).^(1/3).*sign(e); i3 = g.t3.*sign(e);
        else
            i1 = 0; i2 = 0; i3 = 0;
        end
        xi1_new = xo.xi1 + dt*(xo.xi2 + i1);
        xi2_new = xo.xi2 + dt*(acc + xo.Dxi + i2);
        Dxi_new = xo.Dxi + dt*i3;
    case 'velocidad'
        if valida
            e = yg + (xo.A2 - A2m) - xo.xi2;
            i2 = g.v1.*sqrt(abs(e)).*sign(e); i3 = g.v2.*sign(e);
        else
            i2 = 0; i3 = 0;
        end
        xi1_new = xo.xi1 + dt*xo.xi2;                    % solo prediccion (no se mide)
        xi2_new = xo.xi2 + dt*(acc + xo.Dxi + i2);
        Dxi_new = xo.Dxi + dt*i3;
    case 'acelerometro'
        % Acelerometro (filas 14-16 de y, S.usa_acel = true): y_a = h_a + J_a u + K_a d,
        % con K_a = [R', -[r_s]x] (grado relativo 0 respecto a D_xi). La componente
        % de D_xi se reconstruye algebraicamente con la fuerza especifica predicha
        % por el modelo nominal (sin D_xi):
        %   f_pred = R'(acc_nom - G) + omega_dot_hat x r_s + omega x (omega x r_s),
        %   omega_dot_hat = f_omega + B_omega delta + D_omega_hat  (canal de rotacion)
        %   D_xi_raw = R (y_a - f_pred),  D_xi_hat <- filtro de 1er orden (O.tau_acel).
        % Con el acelerometro saturado (empuje, |f| > 16 g) no se actualiza.
        % La velocidad GNSS (si la hay) corrige solo xi2_hat (Levant de 1er orden,
        % sin integrador), para que alpha y beta del modelo nominal no deriven.
        ya = y(14:16);
        Rm = rotacion_312(xo.eta);
        MI = masa_inercia(xo.ma, 0, Pmod);
        r_s = [MI.x_CG - O.S.x_imu; 0; 0];
        G = [0; 0; Pmod.g];
        omm = yom; if ~all(isfinite(omm)), omm = xo.om; end
        omdot = omd + xo.Dom;
        f_pred = Rm.'*(acc - G) + cross(omdot, r_s) + cross(omm, cross(omm, r_s));
        tau_a = 0.02; if isfield(O, 'tau_acel'), tau_a = O.tau_acel; end
        if all(isfinite(ya)) && all(abs(ya) < 0.99*O.S.acel_sat)
            Draw = Rm*(ya - f_pred);
            Dxi_new = xo.Dxi + (dt/tau_a)*(Draw - xo.Dxi);
        else
            Dxi_new = xo.Dxi;
        end
        if valida
            e = yg + (xo.A2 - A2m) - xo.xi2;
            i2 = g.v1.*sqrt(abs(e)).*sign(e);
        else
            i2 = 0;
        end
        xi1_new = xo.xi1 + dt*xo.xi2;
        xi2_new = xo.xi2 + dt*(acc + xo.Dxi + i2);
end
% acumuladores de prediccion (parte sin inyeccion) y bufer
xo.A1 = xo.A1 + dt*xo.xi2;
xo.A2 = xo.A2 + dt*(acc + xo.Dxi);
xo.bt(end+1) = t; xo.bA1(:,end+1) = xo.A1; xo.bA2(:,end+1) = xo.A2;
keep = xo.bt >= t - 0.4;
xo.bt = xo.bt(keep); xo.bA1 = xo.bA1(:,keep); xo.bA2 = xo.bA2(:,keep);

%% --- masa de agua (modelo nominal; no se mide)
xo.ma = max(0, xo.ma + dt*dxh(13));

xo.xi1 = xi1_new; xo.xi2 = xi2_new; xo.Dxi = Dxi_new;
xo.om = om_new; xo.Dom = Dom_new; xo.t = t;
d_hat = [xo.Dxi; xo.Dom];
end

%% ------------------------------------------------------------------------
function g = ganancias(O)
Dx = O.Dbar(1:3); Dw = O.Dbar(4:6);
esc = 'levant';                                          % por defecto (ver encabezado)
if isfield(O, 'escala') && ~isempty(O.escala), esc = O.escala; end
switch esc
    case 'levant',    c2 = 1.5*sqrt(3); e2 = 2/3;   % Levant 2003 llevado a forma no recursiva
    case 'articulo',  c2 = 1.5;         e2 = 1/2;   % solo para comparacion
    case 'levant_nr', c2 = 1.5;         e2 = 2/3;   % solo para comparacion
    otherwise, error('observador:escala', 'O.escala desconocida: %s', esc);
end
g.t1 = 3*Dx.^(1/3); g.t2 = c2*Dx.^e2; g.t3 = 1.1*Dx;    % traslacion, 3 estados
g.v1 = 1.5*Dx.^(1/2); g.v2 = 1.1*Dx;                    % traslacion, 2 estados
g.r1 = 1.5*Dw.^(1/2); g.r2 = 1.1*Dw;                    % rotacion, 2 estados
end

function [A1, A2] = buscar(xo, tm)
if tm <= xo.bt(1)
    A1 = xo.bA1(:,1); A2 = xo.bA2(:,1);
elseif tm >= xo.bt(end)
    A1 = xo.bA1(:,end); A2 = xo.bA2(:,end);
else
    A1 = interp1(xo.bt, xo.bA1.', tm).'; A2 = interp1(xo.bt, xo.bA2.', tm).';
end
end
