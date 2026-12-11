function [CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, N, xh_c, eta_f_deg, xt_c, eta_t_deg)
% DVM  Método de Torbellinos Discretos para perfiles NACA 5 dígitos con flap y tab.
%   [CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, N, xh_c, eta_f_deg, xt_c, eta_t_deg)
%
%   Entradas (distancias adimensionales con la cuerda c):
%     designacio  línea media NACA 5 dígitos (210, 220, 230, ...)
%     alfa_deg    ángulo de ataque [º]
%     N           número de paneles
%     xh_c        posición x_h/c de la charnela del flap (opcional, 1 = sin flap)
%     eta_f_deg   deflexión del flap [º] (por defecto 0; positiva hacia abajo)
%     xt_c        posición x_t/c de la charnela del tab (opcional, 1 = sin tab)
%     eta_t_deg   deflexión del tab [º] (por defecto 0; positiva hacia abajo)
%     Si ambos están activos, se requiere 0 <= xh_c < xt_c < 1.
%   Salidas:
%     CL    coeficiente de sustentación
%     CMLE  coeficiente de momento respecto al borde de ataque (positivo morro arriba)
%     CH    coeficiente de momento de charnela del flap (referido a c_f)
%     geo   geometría, circulación, sustentación por panel (geo.dCL) y momento de charnela del tab (geo.CH_tab,
%           referido a c_t; cero sin tab)

if nargin < 4, xh_c = 1;      end
if nargin < 5, eta_f_deg = 0; end
if nargin < 6, xt_c = 1;      end
if nargin < 7, eta_t_deg = 0; end

validateattributes(alfa_deg, {'numeric'}, {'real', 'finite', 'scalar'}, mfilename, 'alfa_deg');
validateattributes(eta_f_deg, {'numeric'}, {'real', 'finite', 'scalar'}, mfilename, 'eta_f_deg');
validateattributes(eta_t_deg, {'numeric'}, {'real', 'finite', 'scalar'}, mfilename, 'eta_t_deg');
validateattributes(N, {'numeric'}, {'real', 'finite', 'scalar', 'integer', 'positive'}, mfilename, 'N');
validateattributes(xh_c, {'numeric'}, {'real', 'finite', 'scalar', '>=', 0, '<=', 1}, mfilename, 'xh_c');
validateattributes(xt_c, {'numeric'}, {'real', 'finite', 'scalar', '>=', 0, '<=', 1}, mfilename, 'xt_c');
xh = double(xh_c);
xt = double(xt_c);
if xh < 1 && xt < 1 && xh >= xt
    error('DVM:CharnelaTab', 'La charnela del tab debe quedar detrás de la del flap.');
end
N = double(N);
cf_c = 1 - xh;
ct_c = 1 - xt;
alfa  = deg2rad(double(alfa_deg));
eta_f = deg2rad(double(eta_f_deg));
eta_t = deg2rad(double(eta_t_deg));

lm = naca5_linea_media(designacio);

%
% (1) Discretización de la geometría
%
nnodos = N + 1;                         % número de puntos sobre la cuerda
limites = unique([0, xh, xt, 1]);   % incluye las charnelas activas
longitudes = diff(limites);
ntramos = numel(longitudes);
if N < ntramos
    error('DVM:PanelesInsuficientes', 'N debe ser al menos %d (un panel por tramo).', ntramos);
end

% Un panel por tramo; el resto se reparte por longitud y mayor resto.
cuotas = (N - ntramos) * longitudes;
paneles = 1 + floor(cuotas);
[~, orden] = sort(cuotas - floor(cuotas), 'descend');
faltan = N - sum(paneles);
paneles(orden(1:faltan)) = paneles(orden(1:faltan)) + 1;

x0 = zeros(1, nnodos);                    % posiciones x originales (sin deflectar)
inicio = 1;
for j = 1:ntramos
    fin = inicio + paneles(j);
    beta = linspace(0, pi, paneles(j) + 1);
    x0(inicio:fin) = limites(j) + longitudes(j) * (0.5 * (1 - cos(beta)));
    x0(fin) = limites(j+1);
    inicio = fin;
end
% Un tramo demasiado corto puede generar nodos coincidentes por redondeo.
if any(diff(x0) <= 0)
    error('DVM:PanelDegenerado', 'La malla tiene nodos coincidentes; compruebe la separación entre charnelas y extremos.');
end
flap = x0(1:N) >= xh;
tab = x0(1:N) >= xt;
if (xh < 1 && ~any(flap)) || (xt < 1 && ~any(tab))
    error('DVM:CharnelaSinPanel', 'Debe haber al menos un panel aguas abajo de cada charnela activa.');
end
coord = [x0; lm.z(x0)];

zh = lm.z(xh);                        % z de las charnelas sobre la línea media
zt = lm.z(xt);
xt_new = xt;  zt_new = zt;

if cf_c > 0 && abs(eta_f) > 0         % deflexión del flap: giro -eta_f sobre (xh, zh)
    rot_f = [cos(-eta_f) -sin(-eta_f); sin(-eta_f) cos(-eta_f)];
    for i = 1:nnodos
        if x0(i) > xh
            v = rot_f * [coord(1,i) - xh; coord(2,i) - zh];
            coord(:,i) = [xh; zh] + v;
        end
    end
    v = rot_f * [xt - xh; zt - zh];   % la charnela del tab gira con el flap
    xt_new = xh + v(1);
    zt_new = zh + v(2);
end

if ct_c > 0 && abs(eta_t) > 0         % deflexión del tab: giro -eta_t sobre la charnela desplazada
    rot_t = [cos(-eta_t) -sin(-eta_t); sin(-eta_t) cos(-eta_t)];
    for i = 1:nnodos
        if x0(i) > xt
            v = rot_t * [coord(1,i) - xt_new; coord(2,i) - zt_new];
            coord(:,i) = [xt_new; zt_new] + v;
        end
    end
end

pchord = zeros(1, N);
pnorm  = zeros(2, N);
ptang  = zeros(2, N);
xvort  = zeros(2, N);
xcont  = zeros(2, N);

for i = 1:N                           % geometría de los paneles
    x1 = coord(:,i);
    x2 = coord(:,i+1);
    pchord(i) = norm(x2 - x1);
    if pchord(i) == 0
        error('DVM:PanelDegenerado', 'La deflexión ha generado un panel de longitud nula.');
    end
    ptang(:,i) = (x2 - x1) / pchord(i);          % vector tangente
    pnorm(:,i) = [-ptang(2,i); ptang(1,i)];      % vector normal (hacia arriba)
    xvort(:,i) = x1 + 0.25*pchord(i)*ptang(:,i); % torbellino a 1/4
    xcont(:,i) = x1 + 0.75*pchord(i)*ptang(:,i); % punto de control a 3/4
end

%
% (2) Ensamblaje y solución del sistema de ecuaciones
%
A   = zeros(N, N);
RHS = zeros(N, 1);
for i = 1:N                           % puntos de control
    xi = xcont(:,i);
    ni = pnorm(:,i);
    for j = 1:N                       % torbellinos
        rx = xi(1) - xvort(1,j);
        rz = xi(2) - xvort(2,j);
        r2 = rx^2 + rz^2;
        u =  rz / (2*pi*r2);          % velocidad inducida por torbellino unitario
        w = -rx / (2*pi*r2);
        A(i,j) = u*ni(1) + w*ni(2);   % coeficiente de influencia
    end
    RHS(i) = -(cos(alfa)*ni(1) + sin(alfa)*ni(2));
end
G = A \ RHS;                          % circulaciones (U = c = 1)

%
% (3) Cálculo de cargas
%
dCL = 2 * G';                         % Kutta-Joukowski por panel
CL = sum(dCL);

% La sustentación es normal a U_inf. Se proyecta el brazo desde el eje
% de giro sobre U_inf; el momento positivo levanta el morro.
dir_U = [cos(alfa), sin(alfa)];
CMLE = -sum(dCL .* (dir_U * xvort));
CH = 0;
CH_tab = 0;
if cf_c > 0
    CH = -sum(dCL(flap) .* (dir_U * (xvort(:,flap) - [xh; zh]))) / cf_c^2;
end
if ct_c > 0
    CH_tab = -sum(dCL(tab) .* (dir_U * (xvort(:,tab) - [xt_new; zt_new]))) / ct_c^2;
end

geo.coord = coord;  geo.xvort = xvort;  geo.xcont = xcont;
geo.pnorm = pnorm;  geo.pchord = pchord;
geo.dCL = dCL;
geo.G = G;          geo.dCp = dCL ./ pchord;
geo.xh = xh; geo.zh = zh; geo.xt = xt_new; geo.zt = zt_new;
geo.lm = lm;
geo.CH_tab = CH_tab;
end
