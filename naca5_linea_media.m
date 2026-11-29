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
    % Serie estándar: m se obtiene iterando xcm = m*(1 - sqrt(m/3))
    m_old = 0.1;
    diff_m = 1;
    while diff_m > 1e-12
        m = xcm + m_old * sqrt(m_old / 3);
        diff_m = abs(m - m_old);
        m_old = m;
    end
    qm = (3*m - 7*m^2 + 8*m^3 - 4*m^4)/sqrt(m - m^2) ...
         - 1.5*(1 - 2*m)*((pi/2) - asin(1 - 2*m));
    k1 = (6 * (0.15 * L)) / qm;      % da exactamente el Cl de diseño

    lm.z    = @(x) (x <  m) .* (k1/6) .* (x.^3 - 3*m*x.^2 + m^2*(3-m)*x) ...
                 + (x >= m) .* (k1*m^3/6) .* (1 - x);
    lm.dzdx = @(x) (x <  m) .* (k1/6) .* (3*x.^2 - 6*m*x + m^2*(3-m)) ...
                 + (x >= m) .* (-k1*m^3/6);

else
    % Serie reflex: valores tabulados (para Cl de diseño 0.3, L = 2)
    % Tabla de líneas medias de NASA TM-4741.
    switch P
        case 2, m = 0.1300; k1 = 51.990;
        case 3, m = 0.2170; k1 = 15.793;
        case 4, m = 0.3180; k1 = 6.520;
        case 5, m = 0.4410; k1 = 3.191;
    end
    k1  = k1 * L/2;    % k1 es proporcional al Cl de diseño
    k21 = (3*(m - xcm)^2 - m^3) / (1 - m)^3;

    lm.z    = @(x) (x <  m) .* (k1/6) .* ((x-m).^3 - k21*(1-m)^3*x - m^3*x + m^3) ...
                 + (x >= m) .* (k1/6) .* (k21*(x-m).^3 - k21*(1-m)^3*x - m^3*x + m^3);
    lm.dzdx = @(x) (x <  m) .* (k1/6) .* (3*(x-m).^2 - k21*(1-m)^3 - m^3) ...
                 + (x >= m) .* (k1/6) .* (3*k21*(x-m).^2 - k21*(1-m)^3 - m^3);
end

lm.L = L; lm.P = P; lm.Q = Q;
lm.Cli = 0.15*L; lm.xcm = xcm;
lm.m = m; lm.k1 = k1; lm.k21 = k21;
end
