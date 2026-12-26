function S = config_sensores(P, varargin)
%CONFIG_SENSORES  Configuracion por defecto de los sensores (struct S).
%   S = config_sensores(P)
%   S = config_sensores(P, 'campo', valor, ...)   % reemplaza campos
%
%   Modo 'seleccion' (por defecto, decision de los autores): y = C*x + b + n.
%   Cada salida mide UN estado, sin mezcla, sin paso directo de u y sin
%   brazo de palanca. x es el estado de 12 del articulo (ec. 9):
%   x = [xi1; xi2; eta1; omega].
%
%   C por defecto (13x12):
%     filas  1-3   xi1   posicion, sensor rapido (NED)  [m]
%     filas  4-6   xi2   velocidad, sensor rapido       [m/s]
%     filas  7-9   eta1  actitud (AHRS)                 [rad]
%     filas 10-12  omega giroscopo                      [rad/s]
%     fila  13     -z_I  barometro (altura)             [m]
%
%   Por fila i: sigma(i), bias(i), tau(i) (correlacion Gauss-Markov; 0 = ruido
%   blanco), fs(i) (muestreo con retencion), lat(i) (latencia) y perdida(i)
%   (true si a la fila le aplica la ventana S.gnss_perdida).
%
%   TODOS LOS VALORES NUMERICOS SON SUPUESTOS.
%   Los de la MPU-6050 vienen de la hoja de datos PS-MPU-6000A-00 rev. 3.4.

d2r = pi/180;

%% --- matriz C por defecto (13x12)
I3 = eye(3); Z3 = zeros(3);
S.modo = 'seleccion';
S.C = [ I3 Z3 Z3 Z3;                 % xi1  (posicion, sensor rapido)
        Z3 I3 Z3 Z3;                 % xi2  (velocidad, sensor rapido)
        Z3 Z3 I3 Z3;                 % eta1 (AHRS)
        Z3 Z3 Z3 I3;                 % omega (giroscopo)
        0 0 -1, zeros(1,9) ];        % -z_I (barometro)
S.nombres = {'x_N nav','y_E nav','z_D nav','vN nav','vE nav','vD nav', ...
             'phi AHRS','theta AHRS','psi AHRS','p giro','q giro','r giro','h baro'};

%% --- Sensor rapido de posicion y velocidad
% 1 kHz; 0.02 m en posicion y 0.02 m/s en velocidad
% (1 sigma, por eje), error Gauss-Markov de 1er orden con tau = 0.1 s en las 6 filas,
% sin latencia ni perdida de datos. Son los valores que recibe el controlador en
% pruebas/simular_duro.m (struct ruido). UNICA FUENTE de estos numeros: los usan
%   - el observador, por las filas 1-6 de y (sensores.m), y
%   - el controlador, por S.ruido_ctrl (abajo) -> pruebas/ruido_controlador.m -> simular_duro.m.
S.nav_fs      = 1000;        % [Hz]
S.nav_sig_pos = 0.02;        % [m]   1 sigma por eje
S.nav_sig_vel = 0.02;        % [m/s] 1 sigma por eje
S.nav_tau     = 0.1;         % [s]   correlacion Gauss-Markov (posicion y velocidad)
S.nav_lat     = 0;           % [s]   sin latencia
S.gnss_perdida = [];         % [s]   sin perdida de datos (nombre de campo que lee sensores.m)

%% --- Lo que ve el CONTROLADOR en actitud, giroscopo y acelerometro
% simular_duro.m suma al estado real ruido blanco de 0.1 deg en los angulos y
% 0.05 deg/s en el giroscopo (sin sesgo), y 0.05 m/s^2 en I al acelerometro del
% estimador de viento. NO coinciden con las filas AHRS / giroscopo / acelerometro
% de abajo, que solo usa el observador.
S.ctrl_sig_ang  = 0.1*d2r;   % [rad]
S.ctrl_sig_gyro = 0.05*d2r;  % [rad/s]
S.ctrl_sig_acc  = 0.05;      % [m/s^2] (simular_duro.m: valor por defecto de ruido.sig_acc)

%% --- AHRS (actitud como medicion) (SUPUESTO)
S.ahrs_fs  = 1000;                       % [Hz]
S.ahrs_sig = [0.1; 0.1; 0.1]*d2r;        % [rad] SUPUESTO: phi, theta, psi
S.ahrs_bias = [0; 0; 0];                 % [rad]

%% --- giroscopo (MPU-6050)
S.giro_fs   = 1000;                      % [Hz]
S.giro_sig  = 0.05*d2r*[1;1;1];   % [rad/s] 0.005 deg/s/sqrt(Hz) (hoja de datos) * sqrt(fs/2)
S.giro_bias = [0; 0; 0];     % [rad/s] SUPUESTO: residuo tras calibrar en la plataforma
                                         %         (sin calibrar, la hoja de datos da ZRO de +-20 deg/s)

%% --- barometro (SUPUESTO: tipo BMP280/BMP388)
S.baro_fs   = 100;                        % [Hz] SUPUESTO
S.baro_sig  = 0.15;                      % [m]  SUPUESTO
S.baro_bias = 0.3;                       % [m]  SUPUESTO: deriva respecto al cero en la plataforma
S.baro_Kps  = 0;                         % [-]  error de toma estatica: dh = -Kps*V^2/(2g)
                                         %      (0 = desactivado; tipico SUPUESTO 0.02-0.1)


                                         
%% --- acelerometro OPCIONAL (no es un estado; MPU-6050)
S.usa_acel  = false;
S.acel_fs   = 1000;                                  % [Hz]
S.acel_sig  = 0.05*[1;1;1];         % [m/s^2] 400 ug/sqrt(Hz) (hoja de datos) * sqrt(fs/2)
S.acel_bias = [0; 0; 0];                   % [m/s^2] SUPUESTO: residuo tras calibrar
                                                     %         (hoja de datos: +-50 mg en X,Y y +-80 mg en Z sin calibrar)
S.acel_sat  = 16*9.81;                               % [m/s^2] rango de +-16 g
S.x_imu     = 0.08;                                  % [m] SUPUESTO: estacion de la IMU desde la nariz (cerca del CG vacio, 0.0702 m)

S.semilla = 1;                                       % semilla del RandStream

%% --- reemplazos
for k = 1:2:numel(varargin)
    S.(varargin{k}) = varargin{k+1};
end

%% --- vectores por fila (se construyen al final para respetar los reemplazos)
if ~isfield(S, 'sigma') || isempty(S.sigma)
    S.sigma = [S.nav_sig_pos*[1;1;1]; S.nav_sig_vel*[1;1;1]; S.ahrs_sig; S.giro_sig; S.baro_sig];
    S.bias  = [zeros(6,1); S.ahrs_bias; S.giro_bias; S.baro_bias];
    S.tau   = [S.nav_tau*ones(6,1); zeros(3,1); zeros(3,1); 0];
    S.fs    = [S.nav_fs*ones(6,1); S.ahrs_fs*ones(3,1); S.giro_fs*ones(3,1); S.baro_fs];
    S.lat   = [S.nav_lat*ones(6,1); zeros(7,1)];
    S.perdida = [true(6,1); false(7,1)];
end

%% --- ruido que recibe el controlador (pruebas/simular_duro.m), de los MISMOS campos
% Posicion y velocidad: el sensor rapido de arriba (nav_*). Actitud, giroscopo y
% acelerometro: ctrl_* (sin cambios). fs: tasa del sensor; simular_duro.m comprueba
% que coincida con la del controlador (1/C.Ts).
S.ruido_ctrl = struct('sig_gyro', S.ctrl_sig_gyro, 'sig_ang', S.ctrl_sig_ang, ...
                      'sig_pos', S.nav_sig_pos, 'sig_vel', S.nav_sig_vel, 'tau_nav', S.nav_tau, ...
                      'sig_acc', S.ctrl_sig_acc, 'fs', S.nav_fs);
end
