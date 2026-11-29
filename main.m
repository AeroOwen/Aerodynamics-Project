%  //////////////////////////////////////////////////////////
%  /  Matlab's pseudo-code example for programming the DVM  /
%  /  220024 Aerodinàmica                                   /
%  /  ESEIAAT_UPC                                           /
%  //////////////////////////////////////////////////////////

% Input parameters (all the distances are dimensionless)
designacio = 230;
alfa_deg = 4;
M = 64;
cf_c = 0.25;
eta_f_deg = 10;
ct_c = 0;
eta_t_deg = 0;

[CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, M, cf_c, eta_f_deg, ct_c, eta_t_deg);
fprintf('CL = %.6f\nCMLE = %.6f\nCH = %.6f\n', CL, CMLE, CH);
if ct_c > 0
    fprintf('CH_tab = %.6f\n', geo.CH_tab);
end

% Camber line and panel geometry
if ~exist('resultados', 'dir'), mkdir('resultados'); end
fig_geom = figure('Name', 'DVM geometry');
plot(geo.coord(1,:), geo.coord(2,:), 'k.-', 'DisplayName', 'Camber line and nodes')
hold on
plot(geo.xvort(1,:), geo.xvort(2,:), 'b.', 'DisplayName', 'Vortices')
plot(geo.xcont(1,:), geo.xcont(2,:), 'r.', 'DisplayName', 'Control points')
normal_length = 0.025;
quiver(geo.xcont(1,:), geo.xcont(2,:), normal_length*geo.pnorm(1,:), ...
    normal_length*geo.pnorm(2,:), 0, 'DisplayName', 'Panel normals')
axis equal
grid on
xlabel('x/c'); ylabel('z/c')
legend('Location', 'best')
exportgraphics(fig_geom, fullfile('resultados', 'main_geometria.png'), 'Resolution', 200);

% Circulation and pressure jump at the vortex points
fig_loads = figure('Name', 'DVM distributions');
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
