function lm = naca5_linea_media(designacio)
% NACA5_LINEA_MEDIA  Parámetros y funciones de la línea media NACA de 5 dígitos.
%   lm = naca5_linea_media(230) devuelve una estructura con:
%     lm.m, lm.k1, lm.k21  parámetros de la línea media
%     lm.z(x)              ordenada de la línea media (x adimensional, 0..1)
%     lm.dzdx(x)           pendiente de la línea media
%   La designación son los 3 primeros dígitos del perfil (LPQ): 210, 220, 230, ...
%   L -> Cl de diseño = 0.15*L ; P -> posición de máxima curvatura = 0.05*P
%   Q = 0 serie estándar ; Q = 1 serie reflex

validateattributes(designacio, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', '>=', 100, '<=', 999}, ...
    mfilename, 'designacio');
designacio = double(designacio);
L = floor(designacio/100);
P = floor(mod(designacio, 100)/10);
Q = mod(designacio, 10);
if ~ismember(Q, [0 1])
    error('NACA5:DesignacionQ', 'El tercer dígito (Q) debe ser 0 (estándar) o 1 (reflex).');
end
if P < 1 + Q || P > 5
    error('NACA5:DesignacionP', 'Para Q=%d, P debe estar entre %d y 5.', Q, 1 + Q);
end
xcm = 0.05*P;          % posición de la máxima curvatura
k21 = 0;

if Q == 0
    % Abbott & von Doenhoff / NASA TM-4741: constantes tabuladas para Cl de diseño 0.3 (L = 2).
    switch P
        case 1, m = 0.0580; k1 = 361.4;
        case 2, m = 0.1260; k1 = 51.64;
        case 3, m = 0.2025; k1 = 15.957;
        case 4, m = 0.2900; k1 = 6.643;
        case 5, m = 0.3910; k1 = 3.230;
    end
    k1 = k1 * L/2;

    lm.z    = @(x) (x <  m) .* (k1/6) .* (x.^3 - 3*m*x.^2 + m^2*(3-m)*x) ...
                 + (x >= m) .* (k1*m^3/6) .* (1 - x);
    lm.dzdx = @(x) (x <  m) .* (k1/6) .* (3*x.^2 - 6*m*x + m^2*(3-m)) ...
                 + (x >= m) .* (-k1*m^3/6);

else
    % Serie reflex: valores tabulados (para Cl de diseño 0.3, L = 2)
    % Abbott & von Doenhoff / NASA TM-4741 (líneas reflex).
    switch P
        case 2, m = 0.1300; k1 = 51.990; k21 = 0.000764;
        case 3, m = 0.2170; k1 = 15.793; k21 = 0.00677;
        case 4, m = 0.3180; k1 = 6.520; k21 = 0.0303;
        case 5, m = 0.4410; k1 = 3.191; k21 = 0.1355;
    end
    k1  = k1 * L/2;    % k1 es proporcional al Cl de diseño

    lm.z    = @(x) (x <  m) .* (k1/6) .* ((x-m).^3 - k21*(1-m)^3*x - m^3*x + m^3) ...
                 + (x >= m) .* (k1/6) .* (k21*(x-m).^3 - k21*(1-m)^3*x - m^3*x + m^3);
    lm.dzdx = @(x) (x <  m) .* (k1/6) .* (3*(x-m).^2 - k21*(1-m)^3 - m^3) ...
                 + (x >= m) .* (k1/6) .* (3*k21*(x-m).^2 - k21*(1-m)^3 - m^3);
end

lm.L = L; lm.P = P; lm.Q = Q;
lm.Cli = 0.15*L; lm.xcm = xcm;
lm.m = m; lm.k1 = k1; lm.k21 = k21;
end
