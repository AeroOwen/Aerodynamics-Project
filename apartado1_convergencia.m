% APARTADO 1 — Estudio de convergencia de malla
% NACA 23012, sin flap, alfa = 4º. Cl y Cm0 (momento libre, respecto a c/4)
% para N = 8, 16, ..., 256 paneles, comparados con la teoría de perfiles delgados (TAT).
clear; clc; close all;

designacio = 230;
alfa_deg   = 4;
xh_c       = 1;
xt_c       = 1;
Nlist      = 2.^(3:8);          % 8, 16, 32, 64, 128, 256
brazo_c4   = 0.25*cosd(alfa_deg); % proyección del punto (c/4, 0) sobre U_inf
N_ref      = 2048;              % malla muy fina como referencia del propio DVM

%% Resultados DVM
nN  = numel(Nlist);
CL  = zeros(1, nN);
CM0 = zeros(1, nN);
for k = 1:nN
    [CL(k), CMLE] = dvm(designacio, alfa_deg, Nlist(k), xh_c, 0, xt_c, 0);
    CM0(k) = CMLE + brazo_c4*CL(k);  % Cm respecto a c/4
end
[CL_ref, CMLE_ref] = dvm(designacio, alfa_deg, N_ref, xh_c, 0, xt_c, 0);
CM0_ref = CMLE_ref + brazo_c4*CL_ref;

%% Valores exactos TAT (integrales de la pendiente de la línea media)
lm  = naca5_linea_media(designacio);
xf  = @(t) 0.5*(1 - cos(t));    % cambio de variable x = (1 - cos(theta))/2
thm = acos(1 - 2*lm.m);         % theta del punto donde cambia la línea media
intTAT = @(g) integral(@(t) lm.dzdx(xf(t)) .* g(t), 0, pi, ...
                       'Waypoints', thm, 'AbsTol', 1e-14, 'RelTol', 1e-12);
alfaL0  = -(1/pi) * intTAT(@(t) cos(t) - 1);    % ángulo de sustentación nula
A1      =  (2/pi) * intTAT(@(t) cos(t));
A2      =  (2/pi) * intTAT(@(t) cos(2*t));
CL_TAT  = 2*pi*(deg2rad(alfa_deg) - alfaL0);
CM0_TAT = (pi/4)*(A2 - A1);

%% Errores (%)
errCL      = 100*(CL  - CL_TAT)  / abs(CL_TAT);
errCM0     = 100*(CM0 - CM0_TAT) / abs(CM0_TAT);
errCL_ref  = 100*(CL  - CL_ref)  / abs(CL_ref);
errCM0_ref = 100*(CM0 - CM0_ref) / abs(CM0_ref);

fprintf('TAT: alfa_L0 = %.4f º | Cl = %.5f | Cm0 = %.5f\n', rad2deg(alfaL0), CL_TAT, CM0_TAT);
fprintf('DVM N = %d: Cl = %.5f | Cm0 = %.5f\n\n', N_ref, CL_ref, CM0_ref);
fprintf('%6s %10s %10s %10s %10s\n', 'N', 'Cl', 'err Cl %', 'Cm0', 'err Cm0 %');
for k = 1:nN
    fprintf('%6d %10.5f %10.3f %10.5f %10.3f\n', Nlist(k), CL(k), errCL(k), CM0(k), errCM0(k));
end

%% Gráficas
fig = figure('Name', 'Apartado 1 - Convergencia', 'Position', [100 100 1000 720]);

subplot(2,2,1)
plot(Nlist, CL, 'o-', 'LineWidth', 1.4); hold on
plot(Nlist([1 end]), CL_TAT*[1 1], 'k--', 'LineWidth', 1.2)
set(gca, 'XScale', 'log', 'XTick', Nlist); grid on
xlabel('N (paneles)'); ylabel('C_l')
legend('DVM', 'TAT', 'Location', 'southeast')
title('Coeficiente de sustentación')

subplot(2,2,2)
plot(Nlist, CM0, 'o-', 'LineWidth', 1.4); hold on
plot(Nlist([1 end]), CM0_TAT*[1 1], 'k--', 'LineWidth', 1.2)
set(gca, 'XScale', 'log', 'XTick', Nlist); grid on
xlabel('N (paneles)'); ylabel('C_{m_0}')
legend('DVM', 'TAT', 'Location', 'southeast')
title('Coeficiente de momento libre (c/4)')

subplot(2,2,3)
loglog(Nlist, abs(errCL), 'o-', 'LineWidth', 1.4); hold on
loglog(Nlist, abs(errCL_ref), 's--', 'LineWidth', 1.2)
set(gca, 'XTick', Nlist); grid on
xlabel('N (paneles)'); ylabel('|error| C_l (%)')
legend('vs TAT', sprintf('vs DVM N = %d', N_ref), 'Location', 'southwest')
title('Error en C_l')

subplot(2,2,4)
loglog(Nlist, abs(errCM0), 'o-', 'LineWidth', 1.4); hold on
loglog(Nlist, abs(errCM0_ref), 's--', 'LineWidth', 1.2)
set(gca, 'XTick', Nlist); grid on
xlabel('N (paneles)'); ylabel('|error| C_{m_0} (%)')
legend('vs TAT', sprintf('vs DVM N = %d', N_ref), 'Location', 'southwest')
title('Error en C_{m_0}')

%% Guardar resultados
if ~exist('resultados', 'dir'), mkdir('resultados'); end
try
    exportgraphics(fig, fullfile('resultados', 'apartado1_convergencia.png'), 'Resolution', 200);
catch
    saveas(fig, fullfile('resultados', 'apartado1_convergencia.png'));
end
T = table(Nlist', CL', errCL', CM0', errCM0', ...
          'VariableNames', {'N', 'Cl', 'errCl_pct', 'Cm0', 'errCm0_pct'});
writetable(T, fullfile('resultados', 'apartado1_convergencia.csv'));
