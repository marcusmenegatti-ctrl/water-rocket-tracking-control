function E = escenarios_observador(semilla, N)
%ESCENARIOS_OBSERVADOR  Sorteos de viento (misma distribucion que el Monte Carlo con viento fuerte).
%   E = escenarios_observador(semilla, N)
%   Viento: U(0, 4) m/s con rumbo U(0, 360) deg, mas una rafaga 1 - cos de
%   U(0, 3) m/s, rumbo U(0, 360) deg, inicio U(0.3, 3.0) s y 0.5 s de duracion.
%   Planta nominal (sin incertidumbre parametrica).
%   Semillas: 7 = DISENO (estimacion de Dbar); 2026 = EVALUACION (como el Monte Carlo).
rs = RandStream('mt19937ar', 'Seed', semilla);
E = cell(N,1);
for i = 1:N
    d.U = 4*rand(rs); d.psi_w = 2*pi*rand(rs);
    d.Ag = 3*rand(rs); d.psi_g = 2*pi*rand(rs); d.tg = 0.3 + 2.7*rand(rs);
    d.vw = @(t) d.U*[cos(d.psi_w); sin(d.psi_w); 0] + ...
        d.Ag*[cos(d.psi_g); sin(d.psi_g); 0]*0.5*(1 - cos(2*pi*(t - d.tg)/0.5))*(t >= d.tg && t <= d.tg + 0.5);
    d.nombre = sprintf('s%d_%02d', semilla, i);
    E{i} = d;
end
end
