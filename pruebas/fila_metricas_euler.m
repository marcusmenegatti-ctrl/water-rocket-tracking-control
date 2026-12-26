function [r, cols, e] = fila_metricas_euler(S, ref, P)
%FILA_METRICAS_EULER  Metricas de un vuelo en una fila.
%   [r, cols, e] = fila_metricas_euler(S, ref, P)
%   e: salida completa de metricas_euler (incluye las RMS en la ventana t >= t_on + 0.1 s).
cols = {'rms_lat','dimp','rms_eq','rms_er','rms_e','max_e','rms_dth','rms_dps','rms_eu','max_eu', ...
        'max_dph','chk','n_sat','nan'};
if nargin == 0, r = []; e = []; return; end            % [~, cols] = fila_metricas_euler()
m = metricas_duras(S, ref, P.delta_max); e = metricas_euler(S);
r = [m.rms_lat, m.dimp, e.rms_eq, e.rms_er, e.rms_e, e.max_e, e.rms_dth, e.rms_dps, e.rms_eu, e.max_eu, ...
     e.max_dph, e.chk, e.n_sat, m.nan];
e.nan = m.nan; e.rms_lat = m.rms_lat;
end
