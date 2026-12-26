function xc = estado_controlador()
%ESTADO_CONTROLADOR  Estado inicial del controlador (al activarse).
%   xc.z          3x3 diferenciador de Levant [n, n_dot, n_ddot] (se inicializa en la 1a muestra)
%   xc.init       false hasta la primera muestra
%   xc.sigma_p    integral de p (alabeo)
%   xc.eta        3x1 integradores del CTA
%   xc.delta_prev 3x1 deflexion de la muestra anterior
%   xc.acc_corr   3x1 correccion filtrada de la aceleracion (medida - modelo sin aleta)
xc.acc_corr = zeros(3,1);
xc.nufb_f = zeros(3,1);                  % realimentacion nu_fb filtrada (opcion 'hibrida')
xc.fb_init = false;
xc.delta_f = zeros(3,1);                 % deflexion filtrada (modo 'delta_f')
xc.acc_init = false;
xc.z = zeros(3,3);
xc.init = false;
xc.sigma_p = 0;
xc.eta = zeros(3,1);
xc.delta_prev = zeros(3,1);
end
