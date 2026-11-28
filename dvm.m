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
%     geo   estructura con la geometría y la circulación (para gráficas)

if nargin < 4, cf_c = 0;      end
if nargin < 5, eta_f_deg = 0; end
if nargin < 6, ct_c = 0;      end
if nargin < 7, eta_t_deg = 0; end

alfa  = deg2rad(alfa_deg);
eta_f = deg2rad(eta_f_deg);
eta_t = deg2rad(eta_t_deg);
xh = 1 - cf_c;     % charnela del flap
xt = 1 - ct_c;     % charnela del tab

lm = naca5_linea_media(designacio);

%
% (1) Discretización de la geometría
%
N = M + 1;                         % número de puntos sobre la cuerda
beta = linspace(0, pi, N);
coord = zeros(2, N);
coord(1,:) = 0.5 * (1 - cos(beta));   % distribución coseno (BA -> BS)
x0 = coord(1,:);                      % posiciones x originales (sin deflectar)
coord(2,:) = lm.z(x0);                % línea media NACA 5 dígitos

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
CL = 0;  CMLE = 0;  CH = 0;
dCL = 2 * G';                         % Kutta-Joukowski por panel
for i = 1:M
    CL   = CL   + dCL(i);
    CMLE = CMLE - dCL(i) * xvort(1,i);            % brazo en x (cos(alfa) ~ 1)
    if cf_c > 0 && x0(i) >= xh - 1e-5             % paneles del flap
        CH = CH - dCL(i) * (xvort(1,i) - xh) / cf_c^2;
    end
end

geo.coord = coord;  geo.xvort = xvort;  geo.xcont = xcont;
geo.pnorm = pnorm;  geo.pchord = pchord;
geo.G = G;          geo.dCp = dCL ./ pchord;
geo.xh = xh; geo.zh = zh; geo.xt = xt_new; geo.zt = zt_new;
geo.lm = lm;
end
