function z = levant_d1(z, f, L, tau, lam)
%LEVANT_D1  Un paso del diferenciador robusto exacto de 1er orden (Levant 1998, 2003).
%   z = levant_d1(z, f, L, tau, lam)
%     z   : mx2, columnas [z0 z1] ~ [f, f'] por componente
%     f   : muestra actual (mx1)
%     L   : cota de |f''|
%     tau : periodo de muestreo
%     lam : [l1 l0] = [1.5 1.1] (Levant 2003)
%   Forma continua (no recursiva, equivalente al super-twisting):
%     z0_dot = -l1 L^(1/2) |z0 - f|^(1/2) sgn(z0 - f) + z1
%     z1_dot = -l0 L sgn(z0 - f)
%   Discretizacion: Euler explicito, mas el termino de Taylor tau^2/2 z1_dot
%   en z0 (Livne y Levant 2014). Precision: |z1 - f'| ~ L tau.
%   Convencion: la entrada z corresponde a t_k; la salida, a t_{k+1}.

e0 = z(:,1) - f;
v1 = -lam(2)*L*sign(e0);
v0 = -lam(1)*sqrt(L)*sqrt(abs(e0)).*sign(e0) + z(:,2);
z = [z(:,1) + tau*v0 + 0.5*tau^2*v1, z(:,2) + tau*v1];
end
