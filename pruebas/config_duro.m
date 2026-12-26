function C = config_duro(variante, P, G)
%CONFIG_DURO  Configuracion de una variante para las pruebas duras.
%   C = config_duro(variante, P, G)
%     variante : 'PD', 'SMC', 'SMC-capa' o 'CTA' (lazo interno; externo PD 'hibrida')
%     G        : ganancias equiparadas (sintonia_equiparada.m); [] = por defecto
%   'SMC-capa' es el SMC con capa limite sat(s/phi) en lugar de sign(s).
%   SUPUESTO: phi = 0.1 rad/s en los tres canales, ~3 veces el ruido de s
%   (s = eps + lambda e: 0.05 deg/s de giroscopo mas lambda*0.1 deg de angulo,
%   ~0.03 rad/s con lambda = 15).
base = variante;
if strcmp(variante, 'SMC-capa'), base = 'SMC'; end
C = config_control(base, P);
C.variante_duro = variante;
if strcmp(variante, 'SMC-capa'), C.smc.phi = 0.1*ones(3,1); end
if nargin >= 3 && ~isempty(G) && isfield(G, matlab.lang.makeValidName(variante))
    g = G.(matlab.lang.makeValidName(variante));
    switch base
        case 'PD'
            C.pd.k1(2:3) = g.k1; C.pd.k2(2:3) = g.k2;
        case 'SMC'
            C.smc.lambda(2:3) = g.lambda;
        case 'CTA'
            C.cta.L(2:3) = g.L;
            C.cta.k1 = C.cta.kfac(1)*C.cta.L.^(2/3); C.cta.k2 = C.cta.kfac(2)*C.cta.L.^(1/2);
            C.cta.k3 = C.cta.kfac(3)*C.cta.L;        C.cta.k4 = C.cta.kfac(4)*C.cta.L;
    end
end
% Sintonia TEORICA de SMC y CTA (G.teoria, de cota_perturbacion.m): la
% ganancia de conmutacion del SMC debe superar la cota de la perturbacion
% igualada (k_delta > |rho/b|) y la L del CTA la cota de su derivada
% (L > |d rho/dt|). Se aplica sobre la sintonia equiparada (lambda del SMC).
if nargin >= 3 && ~isempty(G) && isfield(G, 'teoria')
    switch base
        case 'SMC'
            C.smc.k_delta = G.teoria.k_delta(:);
        case 'CTA'
            C.cta.L = G.teoria.L(:);
            C.cta.k1 = C.cta.kfac(1)*C.cta.L.^(2/3); C.cta.k2 = C.cta.kfac(2)*C.cta.L.^(1/2);
            C.cta.k3 = C.cta.kfac(3)*C.cta.L;        C.cta.k4 = C.cta.kfac(4)*C.cta.L;
    end
end
end
