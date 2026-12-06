% APARTADO 2 — Helio H-295 Super Courier: efecto del tab de compensación
clear; clc; close all;

W = 1542;                     % peso máximo al despegue [kgf]
g0 = 9.80665;                 % conversión [N/kgf]
S = 21.5;                     % superficie alar [m^2]
b = 39*0.3048;                % envergadura publicada: 39 ft (11.89 m)
c = S/b;                      % se adopta la cuerda media geométrica (~1.81 m)
rho = 1.225;                  % densidad ISA al nivel del mar [kg/m^3]
V = 90:5:120;                 % [km/h]
alfas = (8:16)';              % [º]
etas_f = 0:5:20;              % [º]
xh_c = 0.75;
xt_c = 0.95;
etas_t = -0.5*etas_f;         % ley del muelle de torsión precargado
cf = (1 - xh_c)*c;            % cuerda del flap [m]
designacio = 230;             % línea media del NACA 23012

salida = 'resultados';
if ~exist(salida, 'dir'), mkdir(salida); end
archivo_N = fullfile(salida, 'N_elegido.mat');
if isfile(archivo_N)
    malla = load(archivo_N, 'N');
    N = malla.N;
else
    N = 64;
    warning('Helio:MallaPorDefecto', 'No se encontró %s. Se usan %d paneles.', archivo_N, N);
end
fprintf('Helio H-295 | N = %d | cuerda media = %.3f m\n', N, c);
fprintf(['Aviso: el DVM es potencial e invíscido (sin pérdida ni resistencia). Los Cl > ~1.8\n' ...
         'a alfa y eta_f altos superan el Cl máximo real del perfil y deben leerse como tendencia.\n' ...
         'Además se usa el Cl 2-D como C_L del ala (sin corrección de alargamiento finito).\n']);
fprintf(['Convenio de signos (igual que dvm.m): Ch y Mh positivos = momento de encabritado,\n' ...
         'que tiende a bajar el borde de salida del flap. Un Mh negativo indica que el aire tiende\n' ...
         'a subir (recoger) el flap; el piloto/mecanismo debe aportar un momento positivo para mantener eta_f.\n']);

%% (a) Coeficientes aerodinámicos
[Alfa, Eta_f] = ndgrid(alfas, etas_f);
Cl_0 = zeros(size(Alfa));
Cl_tab = Cl_0;
Ch_0 = Cl_0;
Ch_tab = Cl_0;
for j = 1:numel(etas_f)
    for i = 1:numel(alfas)
        [Cl_0(i,j), ~, Ch_0(i,j)] = dvm(designacio, alfas(i), N, xh_c, etas_f(j), xt_c, 0);
        [Cl_tab(i,j), ~, Ch_tab(i,j)] = dvm(designacio, alfas(i), N, xh_c, etas_f(j), xt_c, etas_t(j));
    end
end
coef = table(Alfa(:), Eta_f(:), -0.5*Eta_f(:), Cl_0(:), Cl_tab(:), Ch_0(:), Ch_tab(:), ...
    'VariableNames', {'alfa_deg', 'eta_f_deg', 'eta_t_deg', 'Cl_sin_tab', 'Cl_con_tab', 'Ch_sin_tab', 'Ch_con_tab'});
writetable(coef, fullfile(salida, 'apartado2_coeficientes.csv'));

colores = lines(numel(etas_f));
etiquetas = compose("\\eta_f = %gº", etas_f);
fig = figure('Name', 'Helio - Coeficientes', 'Position', [100 100 1100 460]);
subplot(1,2,1)
graficar_pares(alfas, Cl_0, Cl_tab, colores, etiquetas)
xlabel('\alpha (º)'); ylabel('C_l')
subplot(1,2,2)
graficar_pares(alfas, Ch_0, Ch_tab, colores, etiquetas)
xlabel('\alpha (º)'); ylabel('C_h')
guardar_figura(fig, salida, 'apartado2_coeficientes.png')

%% (b) Diferencias porcentuales por efecto del tab
dCl_pct = diferencia_pct(Cl_0, Cl_tab);
dCh_pct = diferencia_pct(Ch_0, Ch_tab);
dCl_pct(:, etas_f == 0) = 0;
dCh_pct(:, etas_f == 0) = 0;
diferencias = table(Alfa(:), Eta_f(:), dCl_pct(:), dCh_pct(:), ...
    'VariableNames', {'alfa_deg', 'eta_f_deg', 'dCl_pct', 'dCh_pct'});
fprintf('\n(b) Efecto del tab para eta_f = 20º\n');
disp(diferencias(diferencias.eta_f_deg == 20, :))
writetable(diferencias, fullfile(salida, 'apartado2_diferencias.csv'));

deflectados = etas_f > 0;
fig = figure('Name', 'Helio - Diferencias porcentuales', 'Position', [100 100 1050 420]);
subplot(1,2,1)
colororder(colores(deflectados,:))
plot(alfas, dCl_pct(:,deflectados), '.-'); grid on
xlabel('\alpha (º)'); ylabel('\Delta C_l (%)')
legend(etiquetas(deflectados), 'Location', 'best')
subplot(1,2,2)
colororder(colores(deflectados,:))
plot(alfas, dCh_pct(:,deflectados), '.-'); grid on
xlabel('\alpha (º)'); ylabel('\Delta C_h (%)')
legend(etiquetas(deflectados), 'Location', 'best')
guardar_figura(fig, salida, 'apartado2_diferencias.png')

%% (c1) Momento de charnela a igual alfa, en los extremos de velocidad
q = 0.5*rho*(V/3.6).^2;
factor = q*cf^2/g0;           % de Ch a Mh por unidad de envergadura [kgf·m/m]
extremos = [1 numel(V)];
tablas = cell(numel(extremos), 1);
fig = figure('Name', 'Helio - Momento a igual alfa', 'Position', [100 100 1350 680]);
for k = 1:numel(extremos)
    j = extremos(k);
    Mh_0 = Ch_0*factor(j);
    Mh_tab = Ch_tab*factor(j);
    dMh = Mh_tab - Mh_0;
    tablas{k} = table(repmat(V(j), numel(Alfa), 1), Alfa(:), Eta_f(:), ...
        Mh_0(:), Mh_tab(:), dMh(:), 'VariableNames', ...
        {'V_kmh', 'alfa_deg', 'eta_f_deg', 'Mh_sin_tab_kgfm_m', 'Mh_con_tab_kgfm_m', 'dMh_kgfm_m'});

    subplot(2,2,2*k-1)
    graficar_pares(alfas, Mh_0, Mh_tab, colores, etiquetas)
    subtitle(sprintf('V = %g km/h', V(j)))
    xlabel('\alpha (º)'); ylabel('M_h (kgf·m/m)')
    subplot(2,2,2*k)
    colororder(colores)
    plot(alfas, dMh, '.-'); grid on
    title(sprintf('Efecto del tab a %g km/h', V(j)))
    xlabel('\alpha (º)'); ylabel('\Delta M_h (kgf·m/m)')
    legend(etiquetas, 'Location', 'best')
end
writetable(vertcat(tablas{:}), fullfile(salida, 'apartado2_momento_alfa.csv'));
guardar_figura(fig, salida, 'apartado2_momento_alfa.png')

%% (c2) Momento de charnela en vuelo horizontal
% Se aproxima el C_L del ala por el C_l bidimensional del perfil.
Cl_req = W*g0./(q*S);
seleccion = find(ismember(etas_f, [10 15 20]));
[Velocidad, Deflexion] = ndgrid(V, etas_f(seleccion));
alfa_0 = zeros(size(Velocidad));
alfa_tab = alfa_0;
Mh_0 = alfa_0;
Mh_tab = alfa_0;
% Para cada V se resuelve con el DVM el alfa que da Cl = Cl_req (fzero) y se
% evalúa Ch con el DVM en ese alfa (sin interpolar ni extrapolar).
for k = 1:numel(seleccion)
    j = seleccion(k);
    for iv = 1:numel(V)
        alfa_0(iv,k)   = fzero(@(a) dvm(designacio, a, N, xh_c, etas_f(j), xt_c, 0) - Cl_req(iv), 8);
        alfa_tab(iv,k) = fzero(@(a) dvm(designacio, a, N, xh_c, etas_f(j), xt_c, etas_t(j)) - Cl_req(iv), 8);
        [~, ~, Ch_a] = dvm(designacio, alfa_0(iv,k), N, xh_c, etas_f(j), xt_c, 0);
        [~, ~, Ch_b] = dvm(designacio, alfa_tab(iv,k), N, xh_c, etas_f(j), xt_c, etas_t(j));
        Mh_0(iv,k)   = factor(iv)*Ch_a;
        Mh_tab(iv,k) = factor(iv)*Ch_b;
    end
end
fuera_0 = alfa_0 < min(alfas) | alfa_0 > max(alfas);
fuera_tab = alfa_tab < min(alfas) | alfa_tab > max(alfas);
dMh = Mh_tab - Mh_0;
dMh_pct = diferencia_pct(Mh_0, Mh_tab);
nivel = table(Velocidad(:), Deflexion(:), alfa_0(:), alfa_tab(:), Mh_0(:), Mh_tab(:), ...
    dMh(:), dMh_pct(:), fuera_0(:), fuera_tab(:), 'VariableNames', ...
    {'V_kmh', 'eta_f_deg', 'alfa_sin_tab_deg', 'alfa_con_tab_deg', ...
     'Mh_sin_tab_kgfm_m', 'Mh_con_tab_kgfm_m', 'dMh_kgfm_m', 'dMh_pct', ...
     'extrap_sin_tab', 'extrap_con_tab'});
fprintf('\n(c2) Vuelo horizontal: extrap = 1 indica alfa de equilibrio fuera del rango estimado %g–%gº.\n', min(alfas), max(alfas));
disp(nivel)
writetable(nivel, fullfile(salida, 'apartado2_momento_nivel.csv'));

fig = figure('Name', 'Helio - Momento en vuelo horizontal');
graficar_pares(V, Mh_0, Mh_tab, colores(seleccion,:), etiquetas(seleccion))
fuera = [Mh_0(fuera_0); Mh_tab(fuera_tab)];
Vfuera = [Velocidad(fuera_0); Velocidad(fuera_tab)];
if ~isempty(fuera)
    plot(Vfuera, fuera, 'ko', 'MarkerSize', 7, 'DisplayName', 'alfa fuera de 8–16º');
end
xlabel('V (km/h)'); ylabel('M_h (kgf·m/m)')
guardar_figura(fig, salida, 'apartado2_momento_nivel.png')

function pct = diferencia_pct(base, con_tab)
pct = nan(size(base));
validos = abs(base) >= 1e-9;
pct(validos) = 100*(con_tab(validos) - base(validos))./abs(base(validos));
end

function graficar_pares(x, sin_tab, con_tab, colores, etiquetas)
hold on
for j = 1:numel(etiquetas)
    plot(x, sin_tab(:,j), '-', 'Color', colores(j,:), 'LineWidth', 1.4, ...
         'DisplayName', etiquetas(j));
    plot(x, con_tab(:,j), '--', 'Color', colores(j,:), 'LineWidth', 1.4, ...
         'HandleVisibility', 'off');
end
grid on
legend('Location', 'best')
title('Continua: sin deflexión del tab; discontinua: con deflexión')
end

function guardar_figura(fig, carpeta, nombre)
archivo = fullfile(carpeta, nombre);
try
    exportgraphics(fig, archivo, 'Resolution', 200);
catch
    saveas(fig, archivo);
end
end
