function Wi = Winv_312(eta1, cf_min)
%WINV_312  Matriz W^{-1}(eta1) de la cinematica 3-1-2: eta1_dot = Winv*omega.
%   Wi = Winv_312([phi; theta; psi], cf_min)                % ec. (12)
%
%   Guarda numerica: la cinematica es singular en cos(phi) = 0 (ec. (12),
%   det W = cos(phi)). Se usa cos(phi) saturado en magnitud a cf_min
%   (P.cf_min), conservando su signo. Si no se da cf_min, no hay guarda.

if nargin < 2, cf_min = 0; end
phi = eta1(1); th = eta1(2);
ct = cos(th); st = sin(th);
cf = cos(phi); sf = sin(phi);

% Guarda: |cos(phi)| >= cf_min
if abs(cf) < cf_min
    s = sign(cf); if s == 0, s = 1; end
    cf = s*cf_min;
end
tf = sf/cf;

% ec. (12)
Wi = [ ct,      0,  st;
       st*tf,   1, -ct*tf;
      -st/cf,   0,  ct/cf ];
end
