% Parámetros de entrada (distancias adimensionales)
designacio = 230;
alfa_deg = 4;
N = 64;
xh_c = 0.75;
eta_f_deg = 10;
xt_c = 1;
eta_t_deg = 0;

[CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, N, xh_c, eta_f_deg, xt_c, eta_t_deg);
fprintf('CL = %.6f\nCMLE = %.6f\nCH = %.6f\n', CL, CMLE, CH);
if xt_c < 1
    fprintf('CH_tab = %.6f\n', geo.CH_tab);
end

% Línea media y geometría de los paneles
if ~exist('resultados', 'dir'), mkdir('resultados'); end
fig_geom = figure('Name', 'Geometría DVM');
plot(geo.coord(1,:), geo.coord(2,:), 'k.-', 'DisplayName', 'Línea media y nodos')
hold on
plot(geo.xvort(1,:), geo.xvort(2,:), 'b.', 'DisplayName', 'Torbellinos')
plot(geo.xcont(1,:), geo.xcont(2,:), 'r.', 'DisplayName', 'Puntos de control')
normal_length = 0.025;
quiver(geo.xcont(1,:), geo.xcont(2,:), normal_length*geo.pnorm(1,:), ...
    normal_length*geo.pnorm(2,:), 0, 'DisplayName', 'Normales a los paneles')
axis equal
grid on
xlabel('x/c'); ylabel('z/c')
legend('Location', 'best')
exportgraphics(fig_geom, fullfile('resultados', 'main_geometria.png'), 'Resolution', 200);

% Circulación y salto de presión en los torbellinos
fig_loads = figure('Name', 'Distribuciones DVM');
tiledlayout(2,1)
nexttile
plot(geo.xvort(1,:), geo.G, '.-')
grid on
xlabel('x/c'); ylabel('\Gamma/(U_\infty c)')
nexttile
plot(geo.xvort(1,:), geo.dCp, '.-')
grid on
xlabel('x/c'); ylabel('\Delta C_p')
exportgraphics(fig_loads, fullfile('resultados', 'main_distribuciones.png'), 'Resolution', 200);

fprintf('Entradas DVM: NACA %d, alfa = %gº, N = %d, x_h/c = %g, eta_f = %gº, x_t/c = %g, eta_t = %gº\n', ...
        designacio, alfa_deg, N, xh_c, eta_f_deg, xt_c, eta_t_deg);
