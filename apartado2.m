% APARTADO 2 (a, b, c) — Tab compensador del flap del Helio 295
% NACA 23012, flap c_f/c = 0.25, tab c_t/c = 0.05.
% Ley del tab (muelle precargado): eta_t = -eta_f/2  (0º -> 0º, 20º -> -10º).
% Se compara cada caso "sin tab" (eta_t = 0) con "con tab" (eta_t = -eta_f/2).
clear; clc; close all;

%% Datos
designacio = 230;
N          = 64;                  % número de paneles elegido en el Apartado 1
cf_c       = 0.25;
ct_c       = 0.05;
alfa_list  = 8:1:16;              % rango de alfa del enunciado [º]
etaf_list  = [5 10 15 20];        % deflexiones del flap [º] (con eta_f = 0 el tab no actúa)
ley_tab    = @(eta_f) -0.5*eta_f; % eta_t lineal entre 0º y -10º

% Avión y atmósfera (nivel del mar)
S    = 21.5;                      % [m^2]
b    = 11.89;                     % envergadura [m]
c    = S/b;                       % cuerda media [m]
cf   = cf_c*c;                    % cuerda del flap [m]
rho  = 1.225;                     % [kg/m^3]
g    = 9.80665;                   % [m/s^2]
V_kmh = [90 120];
V     = V_kmh/3.6;                % [m/s]
k_Mh  = 0.5*rho*V.^2*cf^2/g;      % Mh [kgf·m/m] = Ch * k_Mh
b_flap = b;                       % envergadura del flap: se toma la del ala (cota superior)

%% (a) Cl y Ch con y sin tab
na = numel(alfa_list);  ne = numel(etaf_list);
CL_s = zeros(ne, na);  CH_s = zeros(ne, na);   % sin tab
CL_t = zeros(ne, na);  CH_t = zeros(ne, na);   % con tab
for i = 1:ne
    ef = etaf_list(i);
    for j = 1:na
        [CL_s(i,j), ~, CH_s(i,j)] = dvm(designacio, alfa_list(j), N, cf_c, ef, ct_c, 0);
        [CL_t(i,j), ~, CH_t(i,j)] = dvm(designacio, alfa_list(j), N, cf_c, ef, ct_c, ley_tab(ef));
    end
end

%% (b) Diferencias (%) debidas al tab, referidas al caso sin tab
dCL_pct = 100*(CL_t - CL_s)./abs(CL_s);   % < 0: el tab quita sustentación
dCH_pct = 100*(CH_t - CH_s)./abs(CH_s);   % > 0: |Ch| se reduce (Ch < 0)

%% (c) Momento de charnela por unidad de envergadura [kgf·m/m]
% Mh(i,j,k): eta_f i, alfa j, velocidad k
Mh_s = CH_s .* reshape(k_Mh, 1, 1, []);
Mh_t = CH_t .* reshape(k_Mh, 1, 1, []);
dMh  = Mh_t - Mh_s;                       % > 0: el tab reduce el momento de picado del flap
% Momento total en la charnela [kgf·m], flap a lo largo de toda la envergadura
MhT_s = Mh_s*b_flap;  MhT_t = Mh_t*b_flap;  dMhT = dMh*b_flap;

%% Resultados en pantalla (eta_f = 20º, caso de diseño)
i20 = find(etaf_list == 20);
fprintf('c = %.3f m, c_f = %.3f m | 1 unidad de Ch = %.2f kgf·m/m (90 km/h), %.2f kgf·m/m (120 km/h)\n\n', ...
        c, cf, k_Mh(1), k_Mh(2));
fprintf('eta_f = 20º, eta_t = -10º, N = %d\n', N);
fprintf('%5s %8s %8s %8s %8s %8s %8s %9s %9s\n', 'alfa', 'Cl sin', 'Cl con', 'dCl %', ...
        'Ch sin', 'Ch con', 'dCh %', 'dMh 90', 'dMh 120');
for j = 1:na
    fprintf('%5d %8.4f %8.4f %8.2f %8.4f %8.4f %8.1f %9.3f %9.3f\n', alfa_list(j), ...
        CL_s(i20,j), CL_t(i20,j), dCL_pct(i20,j), CH_s(i20,j), CH_t(i20,j), ...
        dCH_pct(i20,j), dMh(i20,j,1), dMh(i20,j,2));
end

fprintf('\nMomento total en la charnela (b_flap = %.2f m), eta_f = 20º [kgf·m]\n', b_flap);
fprintf('%5s %9s %9s %9s %9s %9s %9s\n', 'alfa', 'sin 90', 'con 90', 'dif 90', 'sin 120', 'con 120', 'dif 120');
for j = 1:na
    fprintf('%5d %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f\n', alfa_list(j), ...
        MhT_s(i20,j,1), MhT_t(i20,j,1), dMhT(i20,j,1), MhT_s(i20,j,2), MhT_t(i20,j,2), dMhT(i20,j,2));
end

%% Gráficas
col = lines(ne);
leg = arrayfun(@(e) sprintf('\\eta_f = %dº', e), etaf_list, 'UniformOutput', false);

% (a) Cl y Ch frente a alfa: 4 gráficas (fila 1: Cl, fila 2: Ch;
%     columna 1: sin tab, columna 2: con tab), misma escala en cada fila
figA = figure('Name', 'Apartado 2a', 'Position', [100 100 1000 720]);
datos   = {CL_s, CL_t; CH_s, CH_t};
ylab    = {'C_l', 'C_h'};
titulos = {'C_l sin tab (\eta_t = 0º)', 'C_l con tab (\eta_t = -\eta_f/2)'; ...
           'C_h del flap sin tab (\eta_t = 0º)', 'C_h del flap con tab (\eta_t = -\eta_f/2)'};
ylims   = {[min([CL_s(:); CL_t(:)]) max([CL_s(:); CL_t(:)])], ...
           [min([CH_s(:); CH_t(:)]) max([CH_s(:); CH_t(:)])]};
for f = 1:2                      % fila: Cl, Ch
    for k = 1:2                  % columna: sin tab, con tab
        subplot(2, 2, 2*(f-1) + k); hold on
        for i = 1:ne
            plot(alfa_list, datos{f,k}(i,:), 'o-', 'Color', col(i,:), 'LineWidth', 1.3);
        end
        margen = 0.05*diff(ylims{f});
        ylim(ylims{f} + [-margen margen])
        grid on; xlabel('\alpha (º)'); ylabel(ylab{f})
        title(titulos{f,k})
        if f == 1, legend(leg, 'Location', 'northwest'); end   % los colores valen para las 4
    end
end

% (b) Diferencias en %
figB = figure('Name', 'Apartado 2b', 'Position', [100 100 1000 420]);
subplot(1,2,1); hold on
for i = 1:ne, plot(alfa_list, dCL_pct(i,:), 'o-', 'Color', col(i,:), 'LineWidth', 1.3); end
grid on; xlabel('\alpha (º)'); ylabel('(C_l^{con} - C_l^{sin}) / C_l^{sin}  (%)')
title('Pérdida de C_l por el tab'); legend(leg, 'Location', 'southeast')
subplot(1,2,2); hold on
for i = 1:ne, plot(alfa_list, dCH_pct(i,:), 'o-', 'Color', col(i,:), 'LineWidth', 1.3); end
grid on; xlabel('\alpha (º)'); ylabel('Reducción de |C_h|  (%)')
title('Reducción de |C_h| por el tab'); legend(leg, 'Location', 'northeast')

% (c) Momento de charnela en kgf·m/m (eta_f = 20º)
figC = figure('Name', 'Apartado 2c', 'Position', [100 100 1000 420]);
subplot(1,2,1); hold on
for k = 1:2
    plot(alfa_list, abs(Mh_s(i20,:,k)), 'o-',  'Color', col(k,:), 'LineWidth', 1.3);
    plot(alfa_list, abs(Mh_t(i20,:,k)), 's--', 'Color', col(k,:), 'LineWidth', 1.3);
end
grid on; xlabel('\alpha (º)'); ylabel('|M_h| (kgf·m/m)')
title('|M_h|, \eta_f = 20º')
legend('90 km/h sin tab', '90 km/h con tab', '120 km/h sin tab', '120 km/h con tab', 'Location', 'east')
subplot(1,2,2); hold on
for i = 1:ne
    plot(alfa_list, dMh(i,:,1), 'o-',  'Color', col(i,:), 'LineWidth', 1.3);
    plot(alfa_list, dMh(i,:,2), 's--', 'Color', col(i,:), 'LineWidth', 1.3, 'HandleVisibility', 'off');
end
grid on; xlabel('\alpha (º)'); ylabel('Reducción de |M_h| (kgf·m/m)')
title('Efecto del tab (continua: 90 km/h, discontinua: 120 km/h)')
legend(leg, 'Location', 'best')

%% Guardar
if ~exist('resultados', 'dir'), mkdir('resultados'); end
nombres = {'apartado2a_Cl_Ch', 'apartado2b_diferencias', 'apartado2c_Mh'};
figs = [figA figB figC];
for f = 1:3
    try
        exportgraphics(figs(f), fullfile('resultados', [nombres{f} '.png']), 'Resolution', 200);
    catch
        saveas(figs(f), fullfile('resultados', [nombres{f} '.png']));
    end
end

[EF, AL] = ndgrid(etaf_list, alfa_list);
T = table(EF(:), ley_tab(EF(:)), AL(:), CL_s(:), CL_t(:), dCL_pct(:), CH_s(:), CH_t(:), dCH_pct(:), ...
          reshape(Mh_s(:,:,1),[],1), reshape(Mh_t(:,:,1),[],1), reshape(dMh(:,:,1),[],1), ...
          reshape(Mh_s(:,:,2),[],1), reshape(Mh_t(:,:,2),[],1), reshape(dMh(:,:,2),[],1), ...
          reshape(dMhT(:,:,1),[],1), reshape(dMhT(:,:,2),[],1), ...
    'VariableNames', {'eta_f', 'eta_t', 'alfa', 'Cl_sin', 'Cl_con', 'dCl_pct', 'Ch_sin', 'Ch_con', ...
                      'dCh_pct', 'Mh_sin_90', 'Mh_con_90', 'dMh_90', 'Mh_sin_120', 'Mh_con_120', 'dMh_120', ...
                      'dMhTotal_90', 'dMhTotal_120'});
writetable(T, fullfile('resultados', 'apartado2_compensacion.csv'));
