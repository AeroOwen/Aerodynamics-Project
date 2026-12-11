% APARTADO 1b — Selección de N, momento de charnela y comparación experimental
% NACA 23012. Requiere dvm.m y naca5_linea_media.m en la misma carpeta.
%   (A) Elección de N mediante un análisis de sensibilidad (velocidad de pérdida)
%   (B) Ch del flap para 0º <= eta_f <= 20º (cf/c = 0.25, eta_t = 0): DVM vs TAT
%   (C) Pendiente de sustentación, alfa_L0 y Cm0: DVM vs TAT vs experimental
clear; clc; close all;
if ~exist('resultados', 'dir'), mkdir('resultados'); end

designacio = 230;
xh_c = 0.75;                 % charnela del flap
xt_c = 0.95;                 % charnela del tab (apartado 2)
xh_limpia = 1;
xt_inactivo = 1;
cf_c = 1 - xh_c;
Nlist = 2.^(3:8);            % 8 ... 256
N_ref = 2048;                % referencia del propio DVM

% Helio 295: peso máximo al despegue, superficie alar y densidad al nivel del mar
W = 1542;                   % kgf
g0 = 9.80665;                % N/kgf
S = 21.5;                   % m^2
rho = 1.225;                 % kg/m^3
V_ref = 90;                  % km/h, velocidad mínima del estudio

%% (A) ELECCIÓN DE N — análisis de sensibilidad
% Vs = sqrt(2*W*g0/(rho*S*Cl)). Si se subestima Cl en una fracción e,
% la velocidad aumenta en dVs = Vs*(1/sqrt(1-e) - 1).
Cl_Vref = 2*W*g0/(rho*S*(V_ref/3.6)^2);
dVs_adm = 0.93;              % km/h (~0.5 kt): hipótesis del grupo, del orden de la
                             % mitad de la menor división legible del anemómetro
e_adm = 1 - (V_ref/(V_ref + dVs_adm))^2;
tol_Cl = 100*e_adm;          % error admisible en Cl (%)
% Criterio para Ch: a q dada, la fuerza del piloto en la palanca del flap y la
% carga estructural de la charnela son proporcionales a Ch. Se exige al Ch la
% misma precisión relativa que al Cl (e_adm). Se muestra también el error
% equivalente en M_h por unidad de envergadura a la q máxima (120 km/h).
c_media = S/(39*0.3048);     % cuerda media del Helio [m] (b = 39 ft)
q_max = 0.5*rho*(120/3.6)^2; % Pa
tol_Ch = tol_Cl;             % error relativo admisible en Ch (%)

% Caso 1: el del estudio de convergencia (alfa = 4º, sin flap)
CL1_ref = dvm(designacio, 4, N_ref, xh_limpia, 0, xt_inactivo, 0);
% Caso 2: el más exigente que se usará (alfa = 16º, eta_f = 20º, eta_t = -10º)
[CL2_ref, ~, CH2_ref] = dvm(designacio, 16, N_ref, xh_c, 20, xt_c, -10);
[~, ~, CH2_sin]       = dvm(designacio, 16, N_ref, xh_c, 20, xt_c,   0);

nN = numel(Nlist);
eCL1 = zeros(1, nN); eCL2 = zeros(1, nN); eCH2 = zeros(1, nN);
for k = 1:nN
    CL1 = dvm(designacio, 4, Nlist(k), xh_limpia, 0, xt_inactivo, 0);
    [CL2, ~, CH2] = dvm(designacio, 16, Nlist(k), xh_c, 20, xt_c, -10);
    eCL1(k) = 100*abs(CL1 - CL1_ref)/abs(CL1_ref);
    eCL2(k) = 100*abs(CL2 - CL2_ref)/abs(CL2_ref);
    eCH2(k) = 100*abs(CH2 - CH2_ref)/abs(CH2_ref);
end

% Una malla solo es admisible si todas las mallas más finas también cumplen.
cumple = [eCL1 <= tol_Cl; eCL2 <= tol_Cl; eCH2 <= tol_Ch];
N_min = zeros(1, size(cumple, 1));
for j = 1:size(cumple, 1)
    ultimo_fallo = find(~cumple(j, :), 1, 'last');
    if isempty(ultimo_fallo)
        N_min(j) = Nlist(1);
    elseif ultimo_fallo == nN
        error('Malla:SinNAdmisible', 'El criterio %d no se cumple en un tramo final de Nlist.', j);
    else
        N_min(j) = Nlist(ultimo_fallo + 1);
    end
end
N = max(N_min);
save(fullfile('resultados', 'N_elegido.mat'), 'N');

fprintf('=== (A) Elección de N ===\n');
fprintf('Cl de referencia del Helio a %.0f km/h: %.4f\n', V_ref, Cl_Vref);
fprintf('Tolerancia: dVs <= %.2f km/h a V = %.0f km/h  ->  |err Cl| <= %.2f %%\n', dVs_adm, V_ref, tol_Cl);
fprintf('Ch de referencia (alfa 16º, eta_f 20º, eta_t -10º): %.4f -> tolerancia |err Ch| <= %.2f %% (%.3f kgf·m/m a 120 km/h)\n', ...
        CH2_ref, tol_Ch, tol_Ch/100*abs(CH2_ref)*q_max*(cf_c*c_media)^2/g0);
fprintf('(Efecto del tab sobre Ch en este caso: %.4f)\n', abs(CH2_ref - CH2_sin));
fprintf('%6s %14s %14s %14s %12s\n', 'N', 'errCl caso1 %', 'errCl caso2 %', 'errCh caso2 %', 'dVs [km/h]');
e_max = max(eCL1, eCL2)/100;
dVs = inf(size(e_max));
validos = e_max < 1;
dVs(validos) = V_ref*(1./sqrt(1 - e_max(validos)) - 1);
for k = 1:nN
    fprintf('%6d %14.4f %14.4f %14.5f %12.3f\n', Nlist(k), eCL1(k), eCL2(k), eCH2(k), ...
            dVs(k));
end
fprintf('N mínima: Cl caso 1 -> %d | Cl caso 2 -> %d | Ch caso 2 -> %d   ==>  N = %d\n\n', N_min(1), N_min(2), N_min(3), N);

figA = figure('Name', 'Apartado 1b - Eleccion de N', 'Position', [100 100 1000 380]);
subplot(1,2,1)
loglog(Nlist, eCL1, 'o-', 'LineWidth', 1.4); hold on
loglog(Nlist, eCL2, 's-', 'LineWidth', 1.4)
yline(tol_Cl, 'r--', sprintf('tolerancia %.2f %%', tol_Cl), 'LineWidth', 1.2);
xline(N, 'k:', sprintf('N = %d', N));
set(gca, 'XTick', Nlist); grid on
xlabel('N (paneles)'); ylabel('|error| C_l (%)')
legend('\alpha = 4º, sin flap', '\alpha = 16º, \eta_f = 20º, \eta_t = -10º', 'Location', 'southwest')
title(sprintf('Error de discretización en C_l (ref. N = %d)', N_ref))
subplot(1,2,2)
loglog(Nlist, eCH2, 's-', 'LineWidth', 1.4); hold on
yline(tol_Ch, 'r--', 'tolerancia', 'LineWidth', 1.2);
xline(N, 'k:', sprintf('N = %d', N));
set(gca, 'XTick', Nlist); grid on
xlabel('N (paneles)'); ylabel('|error| C_h (%)')
title('Error de discretización en C_h (caso 2)')
exportgraphics(figA, fullfile('resultados', 'apartado1b_eleccion_N.png'), 'Resolution', 200);

%% (B) MOMENTO DE CHARNELA vs eta_f: DVM vs TAT
alfa_B = 4;                  % mismo alfa que el resto del apartado 1
etas   = 0:2:20;
CH_dvm = zeros(size(etas));
for j = 1:numel(etas)
    [~, ~, CH_dvm(j)] = dvm(designacio, alfa_B, N, xh_c, etas(j), xt_inactivo, 0);
end
CH_tat = ch_tat(designacio, alfa_B, cf_c, etas);
dCH    = 100*(CH_dvm - CH_tat)./abs(CH_tat);

fprintf('=== (B) Momento de charnela (alfa = %dº, cf/c = %.2f, N = %d) ===\n', alfa_B, cf_c, N);
fprintf('%8s %12s %12s %10s\n', 'eta_f', 'Ch DVM', 'Ch TAT', 'dif %');
for j = 1:numel(etas)
    fprintf('%8d %12.5f %12.5f %10.2f\n', etas(j), CH_dvm(j), CH_tat(j), dCH(j));
end
fprintf('\n');

figB = figure('Name', 'Apartado 1b - Momento de charnela', 'Position', [100 100 900 380]);
subplot(1,2,1)
plot(etas, CH_dvm, 'o-', 'LineWidth', 1.4); hold on
plot(etas, CH_tat, 'k--', 'LineWidth', 1.4)
grid on; xlabel('\eta_f (º)'); ylabel('C_h')
legend(sprintf('DVM (N = %d)', N), 'TAT', 'Location', 'southwest')
title(sprintf('C_h del flap, \\alpha = %dº, c_f/c = %.2f', alfa_B, cf_c))
subplot(1,2,2)
plot(etas, dCH, 'o-', 'LineWidth', 1.4); grid on
xlabel('\eta_f (º)'); ylabel('(C_h^{DVM} - C_h^{TAT}) / |C_h^{TAT}| (%)')
title('Diferencia DVM - TAT')
exportgraphics(figB, fullfile('resultados', 'apartado1b_charnela.png'), 'Resolution', 200);
writetable(table(etas', CH_dvm', CH_tat', dCH', 'VariableNames', {'eta_f', 'Ch_DVM', 'Ch_TAT', 'dif_pct'}), ...
           fullfile('resultados', 'apartado1b_charnela.csv'));

%% (C) PENDIENTE, alfa_L0 y Cm0: DVM vs TAT vs experimental
alfa_C = 4;
CLm = dvm(designacio, alfa_C - 1, N, xh_limpia, 0, xt_inactivo, 0);
CLp = dvm(designacio, alfa_C + 1, N, xh_limpia, 0, xt_inactivo, 0);
[CL4, CMLE4] = dvm(designacio, alfa_C, N, xh_limpia, 0, xt_inactivo, 0);
% Cl = B*cos(alfa) + D*sin(alfa). La diferencia central da la pendiente local.
a_dvm   = (CLp - CLm)/2;                          % 1/º, en alfa = 4º
% Raíz más cercana de Cl a partir de Cl(4º) y la derivada por radián.
aL0_dvm = alfa_C - atan2d(CL4, (CLp - CLm)/(2*sind(1)));
Cm0_dvm = CMLE4 + 0.25*cosd(alfa_C)*CL4;          % respecto a c/4

lm  = naca5_linea_media(designacio);
xf  = @(t) 0.5*(1 - cos(t));
thm = acos(1 - 2*lm.m);
intTAT = @(g) integral(@(t) lm.dzdx(xf(t)) .* g(t), 0, pi, 'Waypoints', thm, ...
                       'AbsTol', 1e-14, 'RelTol', 1e-12);
a_tat   = 2*pi*pi/180;                            % 1/º
aL0_tat = rad2deg(-(1/pi)*intTAT(@(t) cos(t) - 1));
Cm0_tat = (pi/4)*((2/pi)*intTAT(@(t) cos(2*t)) - (2/pi)*intTAT(@(t) cos(t)));

% ---- VALORES EXPERIMENTALES (NACA 23012, superficie lisa)
% Abbott, von Doenhoff & Stivers, NACA TR 824 (1945), p. 146, NACA 23012, R = 6e6
a_exp   = 0.107;    % pendiente dCl/dalfa [1/º]
aL0_exp = -1.2;     % ángulo de sustentación nula [º]
Cm0_exp = -0.012;   % Cm respecto a c/4

nombres = {'dCl/dalfa [1/º]'; 'alfa_L0 [º]'; 'Cm0 libre (c/4)'};
DVM = [a_dvm; aL0_dvm; Cm0_dvm];
TAT = [a_tat; aL0_tat; Cm0_tat];
EXP = [a_exp; aL0_exp; Cm0_exp];
dif_DVM_EXP = 100*(DVM - EXP)./abs(EXP);
dif_TAT_EXP = 100*(TAT - EXP)./abs(EXP);
TC = table(DVM, TAT, EXP, dif_DVM_EXP, dif_TAT_EXP, 'RowNames', nombres);
fprintf('=== (C) Comparación con datos experimentales (N = %d) ===\n', N);
[CLr, CMLEr] = dvm(designacio, alfa_C, N_ref, xh_limpia, 0, xt_inactivo, 0);
fprintf(['Nota: Cm0 converge más lento que Cl. Con N = %d el DVM da Cm0 = %.5f;\n' ...
         'con N = %d (malla convergida) da %.5f.\n'], N, Cm0_dvm, N_ref, CMLEr + 0.25*cosd(alfa_C)*CLr);
disp(TC)
if any(isnan(EXP))
    fprintf('*** Rellenad a_exp, aL0_exp y Cm0_exp con los valores de Abbott & von Doenhoff ***\n');
end
writetable(TC, fullfile('resultados', 'apartado1b_experimental.csv'), 'WriteRowNames', true);

%% ======================================================================
function CH = ch_tat(designacio, alfa_deg, cf_c, eta_f_deg)
% CH_TAT  Momento de charnela del flap según la teoría de perfiles delgados.
%   Pendiente de la línea media deflectada (ángulos pequeños):
%       dz/dx = dz_c/dx            para x <  x_h
%       dz/dx = dz_c/dx - eta_f    para x >= x_h
%   DCp(t) = 4 [A0 (1+cos t)/sin t + sum An sin(n t)]
%   Ch = -(1/cf^2) * int_{x_h}^{1} DCp (x - x_h) dx  (mismo convenio que dvm.m)
nmax = 200;                                   % términos de la serie de Fourier
lm   = naca5_linea_media(designacio);
xf   = @(t) 0.5*(1 - cos(t));
thm  = acos(1 - 2*lm.m);
xh   = 1 - cf_c;
th   = acos(1 - 2*xh);                        % theta de la charnela
alfa = deg2rad(alfa_deg);
eta  = deg2rad(eta_f_deg);

% Contribución de la curvatura (independiente de alfa y eta_f)
Ic = zeros(1, nmax + 1);
for n = 0:nmax
    Ic(n+1) = integral(@(t) lm.dzdx(xf(t)) .* cos(n*t), 0, pi, ...
                       'Waypoints', thm, 'AbsTol', 1e-13, 'RelTol', 1e-10);
end
% Integrales de carga sobre el flap
I0 = integral(@(t) (1 + cos(t)) .* (cos(th) - cos(t)), th, pi);
In = zeros(1, nmax);
for n = 1:nmax
    In(n) = integral(@(t) sin(n*t) .* sin(t) .* (cos(th) - cos(t)), th, pi, ...
                     'AbsTol', 1e-13, 'RelTol', 1e-10);
end

nn = 1:nmax;
CH = zeros(size(eta));
for j = 1:numel(eta)
    A0 = alfa - Ic(1)/pi + eta(j)*(pi - th)/pi;
    An = (2/pi)*Ic(2:end) + (2*eta(j)/pi) * sin(nn*th)./nn;
    CH(j) = -(A0*I0 + sum(An .* In)) / cf_c^2;
end
end
