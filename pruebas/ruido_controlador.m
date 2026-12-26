function ruido = ruido_controlador(P, varargin)
%RUIDO_CONTROLADOR  Ruido de medicion que recibe el CONTROLADOR en simular_duro.m.
%   ruido = ruido_controlador(P)                  % valores por defecto
%   ruido = ruido_controlador(P, 'campo', valor)  % mismos reemplazos que config_sensores
%   Devuelve config_sensores(P, ...).ruido_ctrl: posicion y velocidad del sensor
%   rapido (nav_sig_pos, nav_sig_vel, nav_tau, nav_fs; las mismas filas 1-6 que ve el
%   observador) y el ruido de actitud, giroscopo y acelerometro del controlador
%   (ctrl_sig_ang, ctrl_sig_gyro, ctrl_sig_acc). Asi controlador y observador toman
%   estos parametros de un solo lugar (modelo/config_sensores.m).
%   Campos: sig_gyro [rad/s], sig_ang [rad], sig_pos [m], sig_vel [m/s], tau_nav [s],
%           sig_acc [m/s^2], fs [Hz].
S = config_sensores(P, varargin{:});
ruido = S.ruido_ctrl;
end
