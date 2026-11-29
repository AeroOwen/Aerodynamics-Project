function [CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, M, cf_c, eta_f_deg, ct_c, eta_t_deg)
% DVM  Método de Torbellinos Discretos para perfiles NACA 5 dígitos con flap y tab.
%   [CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, M, cf_c, eta_f_deg, ct_c, eta_t_deg)
%
%   Entradas (distancias adimensionales con la cuerda c):
%     designacio  línea media NACA 5 dígitos (210, 220, 230, ...)
%     alfa_deg    ángulo de ataque [º]
%     M           número de paneles
%     cf_c        cuerda del flap c_f/c   (opcional, 0 = sin flap)
%     eta_f_deg   deflexión del flap [º]  (positiva = borde de salida hacia abajo)
%     ct_c        cuerda del tab c_t/c    (opcional, 0 = sin tab)
%     eta_t_deg   deflexión del tab [º]
%   Salidas:
%     CL    coeficiente de sustentación
%     CMLE  coeficiente de momento respecto al borde de ataque (positivo morro arriba)
%     CH    coeficiente de momento de charnela del flap (referido a c_f)
%     geo   geometría, circulación y momento de charnela del tab (geo.CH_tab,
%           referido a c_t; cero sin tab)

if nargin < 4, cf_c = 0;      end
if nargin < 5, eta_f_deg = 0; end
if nargin < 6, ct_c = 0;      end
if nargin < 7, eta_t_deg = 0; end

validateattributes(alfa_deg, {'numeric'}, {'real', 'finite', 'scalar'}, mfilename, 'alfa_deg');
validateattributes(eta_f_deg, {'numeric'}, {'real', 'finite', 'scalar'}, mfilename, 'eta_f_deg');
validateattributes(eta_t_deg, {'numeric'}, {'real', 'finite', 'scalar'}, mfilename, 'eta_t_deg');
validateattributes(M, {'numeric'}, {'real', 'finite', 'scalar', 'integer', 'positive'}, mfilename, 'M');
validateattributes(cf_c, {'numeric'}, {'real', 'finite', 'scalar', '>=', 0, '<=', 1}, mfilename, 'cf_c');
validateattributes(ct_c, {'numeric'}, {'real', 'finite', 'scalar', '>=', 0, '<=', 1}, mfilename, 'ct_c');
if cf_c > 0 && ct_c > cf_c
    error('DVM:CuerdaTab', 'La cuerda del tab no puede superar la del flap cuando ambos están activos.');
end
M = double(M);
cf_c = double(cf_c);
ct_c = double(ct_c);
alfa  = deg2rad(double(alfa_deg));
eta_f = deg2rad(double(eta_f_deg));
eta_t = deg2rad(double(eta_t_deg));
xh = 1 - cf_c;     % charnela del flap
xt = 1 - ct_c;     % charnela del tab

lm = naca5_linea_media(designacio);

%
% (1) Discretización de la geometría
%
N = M + 1;                         % número de puntos sobre la cuerda
limites = unique([0, xh, xt, 1]);   % incluye las charnelas activas
longitudes = diff(limites);
ntramos = numel(longitudes);
if M < ntramos
    error('DVM:PanelesInsuficientes', 'M debe ser al menos %d (un panel por tramo).', ntramos);
end

% Un panel por tramo; el resto se reparte por longitud y mayor resto.
cuotas = (M - ntramos) * longitudes;
paneles = 1 + floor(cuotas);
[~, orden] = sort(cuotas - floor(cuotas), 'descend');
faltan = M - sum(paneles);
paneles(orden(1:faltan)) = paneles(orden(1:faltan)) + 1;

x0 = zeros(1, N);                    % posiciones x originales (sin deflectar)
inicio = 1;
for j = 1:ntramos
    fin = inicio + paneles(j);
    beta = linspace(0, pi, paneles(j) + 1);
    x0(inicio:fin) = limites(j) + longitudes(j) * (0.5 * (1 - cos(beta)));
    x0(fin) = limites(j+1);
    inicio = fin;
end
coord = [x0; lm.z(x0)];

zh = lm.z(xh);                        % z de las charnelas sobre la línea media
zt = lm.z(xt);
xt_new = xt;  zt_new = zt;

if cf_c > 0 && abs(eta_f) > 0         % deflexión del flap: giro -eta_f sobre (xh, zh)
    rot_f = [cos(-eta_f) -sin(-eta_f); sin(-eta_f) cos(-eta_f)];
    for i = 1:N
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
    for i = 1:N
        if x0(i) > xt
            v = rot_t * [coord(1,i) - xt_new; coord(2,i) - zt_new];
            coord(:,i) = [xt_new; zt_new] + v;
        end
    end
end

pchord = zeros(1, M);
pnorm  = zeros(2, M);
ptang  = zeros(2, M);
xvort  = zeros(2, M);
xcont  = zeros(2, M);

for i = 1:M                           % geometría de los paneles
    x1 = coord(:,i);
    x2 = coord(:,i+1);
    pchord(i) = norm(x2 - x1);
    ptang(:,i) = (x2 - x1) / pchord(i);          % vector tangente
    pnorm(:,i) = [-ptang(2,i); ptang(1,i)];      % vector normal (hacia arriba)
    xvort(:,i) = x1 + 0.25*pchord(i)*ptang(:,i); % torbellino a 1/4
    xcont(:,i) = x1 + 0.75*pchord(i)*ptang(:,i); % punto de control a 3/4
end

%
% (2) Ensamblaje y solución del sistema de ecuaciones
%
A   = zeros(M, M);
RHS = zeros(M, 1);
for i = 1:M                           % puntos de control
    xi = xcont(:,i);
    ni = pnorm(:,i);
    for j = 1:M                       % torbellinos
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
    flap = x0(1:M) >= xh;
    CH = -sum(dCL(flap) .* (dir_U * (xvort(:,flap) - [xh; zh]))) / cf_c^2;
end
if ct_c > 0
    tab = x0(1:M) >= xt;
    CH_tab = -sum(dCL(tab) .* (dir_U * (xvort(:,tab) - [xt_new; zt_new]))) / ct_c^2;
end

geo.coord = coord;  geo.xvort = xvort;  geo.xcont = xcont;
geo.pnorm = pnorm;  geo.pchord = pchord;
geo.G = G;          geo.dCp = dCL ./ pchord;
geo.xh = xh; geo.zh = zh; geo.xt = xt_new; geo.zt = zt_new;
geo.lm = lm;
geo.CH_tab = CH_tab;
end
