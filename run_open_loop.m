%RUN_OPEN_LOOP  Nominal open-loop flight without wind (Section 5.2).
s = setup_simulation(); r = s.ref;
k = find(r.X(:,3) > 0 & r.t > 0.5, 1);                          % ground impact
V = vecnorm(r.X(1:k,4:6), 2, 2);
fprintf('Open loop: apogee %.2f m, range %.2f m, flight time %.2f s, maximum speed %.2f m/s\n', ...
    max(-r.X(1:k,3)), r.X(k,1), r.t(k), max(V));
