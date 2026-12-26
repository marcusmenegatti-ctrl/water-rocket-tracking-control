function [valor, terminal, direccion] = eventos_cohete(~, x, P, activos)
%EVENTOS_COHETE  Eventos para ode45 que ubican las discontinuidades.
%   activos: logico 1x3 que dice que eventos se vigilan:
%     1) fin de propulsion: m_a = 0                   (corte de ec. 19)
%     2) salida del riel:   s = L_riel                 (fin de la restriccion)
%     3) impacto con suelo: z_I = 0, bajando          (fin de la simulacion)
%   Todos son terminales. El integrador se reinicia en 1 y 2 para no
%   integrar a traves de la discontinuidad.
if nargin < 4, activos = [true true true]; end

u_r = direccion_riel(P);
s   = u_r.'*(x(1:3) - P.pos_lanz);

valor     = [x(13); s - P.L_riel; x(3)];
terminal  = [1; 1; 1];
direccion = [-1; 1; 1];
valor(~activos) = 1;       % eventos inactivos: valor constante, sin cruce
end
