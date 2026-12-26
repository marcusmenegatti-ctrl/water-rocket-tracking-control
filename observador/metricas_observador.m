function M = metricas_observador(R, Dh, Dh_ref, t_gnss, tg)
%METRICAS_OBSERVADOR  Metricas por componente de d = [D_xi; D_omega].
%   M = metricas_observador(R, Dh, Dh_ref, t_gnss, tg)
%     Dh     : estimacion (N x 6)
%     Dh_ref : estimacion del caso sin ruido (para la amplificacion), o []
%     t_gnss : fin de la perdida de GNSS (ventana de D_xi)
%     tg     : inicio de la rafaga (o NaN)
%   Ventanas (SUPUESTO): D_xi, t >= t_gnss (sin el riel ni la perdida de GNSS);
%   D_omega, t >= t_riel + 5 ms.
%     rms      error RMS de d_hat - d_true en la ventana
%     rms_bal  error RMS en la fase balistica asentada (t >= t_on + 0.1 s, y t >= t_gnss en D_xi)
%     t_conv   tiempo desde el inicio de la ventana hasta que la media movil
%              de 50 ms de |error| queda por debajo de tol = 10% de max|d_true|
%              (de la ventana) hasta el final; Inf si no converge
%     rafaga   error RMS en [tg + 0.5, tg + 0.8] s (justo despues de la rafaga de 0.5 s)
%     ruido    RMS de Dh - Dh_ref en la ventana (amplificacion del ruido de sensores)
%     rel      rms / RMS(d_true) en la ventana
t = R.tk; E = Dh - R.D;
w0 = [t_gnss*ones(1,3), (R.t_riel + 0.005)*ones(1,3)];
M = struct('rms', NaN(1,6), 'rms_bal', NaN(1,6), 't_conv', NaN(1,6), 'rafaga', NaN(1,6), 'ruido', NaN(1,6), 'rel', NaN(1,6));
for i = 1:6
    w = t >= w0(i);
    M.rms(i) = rms(E(w,i));
    M.rel(i) = M.rms(i)/max(rms(R.D(w,i)), eps);
    wb = w & t >= R.t_on + 0.1;
    M.rms_bal(i) = rms(E(wb,i));
    tol = 0.1*max(abs(R.D(w,i)));
    em = movmean(abs(E(w,i)), 50); tw = t(w);
    j = find(em > tol, 1, 'last');
    if isempty(j), M.t_conv(i) = 0; elseif j == numel(em), M.t_conv(i) = Inf; else, M.t_conv(i) = tw(j+1) - w0(i); end
    if isfinite(tg)
        wr = t >= tg + 0.5 & t <= tg + 0.8;
        if any(wr) && t(end) >= tg + 0.8, M.rafaga(i) = rms(E(wr,i)); end
    end
    if ~isempty(Dh_ref), M.ruido(i) = rms(Dh(w,i) - Dh_ref(w,i)); end
end
end
