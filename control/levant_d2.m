function z = levant_d2(z, f, L, tau, lam)
%LEVANT_D2  Un paso del diferenciador de Levant de 2o orden (Levant 2003).
%   z = levant_d2(z, f, L, tau, lam)
%     z   : 3x3 (o mx3), columnas [z0 z1 z2] ~ [f, f', f''] por componente
%     f   : muestra actual de la senal (mx1)
%     L   : cota de |f'''|
%     tau : periodo de muestreo
%     lam : [l0 l1 l2] = [3 1.5 1.1] (Levant 2003, forma recursiva)
%
%   Forma continua (Levant 2003, Int. J. Control 76(9-10)):
%     v0 = -l0 L^(1/3) |z0-f|^(2/3) sgn(z0-f) + z1,       z0_dot = v0
%     v1 = -l1 L^(1/2) |z1-v0|^(1/2) sgn(z1-v0) + z2,     z1_dot = v1
%                                                         z2_dot = -l2 L sgn(z2-v1)
%   Discretizacion: Euler explicito, mas el termino de Taylor tau^2/2 z2 en
%   z0 (Livne y Levant, 2014), que mejora la precision sin cambiar la
%   estructura. Precision con muestreo tau: |z_i - f^(i)| ~ L tau^(3-i).
%   Convencion: la entrada z corresponde al instante t_k (ya usada por el
%   control en t_k); la salida es la estimacion en t_{k+1}.

sgnp = @(x, a) abs(x).^a.*sign(x);
e0 = z(:,1) - f;
v0 = -lam(1)*L^(1/3)*sgnp(e0, 2/3) + z(:,2);
e1 = z(:,2) - v0;
v1 = -lam(2)*L^(1/2)*sgnp(e1, 1/2) + z(:,3);
e2 = z(:,3) - v1;
v2 = -lam(3)*L*sign(e2);
z = [z(:,1) + tau*v0 + 0.5*tau^2*z(:,3), ...
     z(:,2) + tau*v1, ...
     z(:,3) + tau*v2];
end
