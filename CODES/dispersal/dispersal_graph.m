clc;
close all;
clear all;
tic;

% ======================================================================
% 3D Stacked Regime Maps Across Initial Mean Temperature T(0)
%
% Purpose
% -------
% Loads the grid-scan results (cell array R) and builds, for each patch k,
% a 29x29 matrix M{k} over (Topt_x, Topt_y) with categorical outcomes:
%   0 = extinction
%   1 = prey-only persistence
%   2 = coexistence without oscillations
%   3 = coexistence with oscillations
%
% Then plots three 3D contour "shelves" (LE, Core, TE), where each shelf is
% a filled contour in the (Topt_x, Topt_y) plane placed at a different
% z-level equal to the initial mean habitat temperature T(0).
%
% Notes
% -----
% - Behavior unchanged: only comments/text tidied up to English.
% - The script assumes 'R.mat' contains a cell array R of size 29x29, and
%   each R{i,j} is a 1x15 vector with regime labels for patches k=1..15.
% - Optional alternative datasets are listed below (kept commented).
% ======================================================================

load('R.mat');  % expects variable R in workspace

% Alternative datasets (kept for convenience; leave commented unless used)
% --- without adaptation, without dispersal
% load('dispersal1.mat');
% load('dispersal1_density_prey.mat');
% load('dispersal1_density_predator.mat');

% --- without adaptation, with dispersal
% load('dispersal2.mat');
% load('dispersal2_density_prey.mat');
% load('dispersal2_density_predator.mat');

% --- with adaptation, with dispersal
% load('dispersal3.mat');
% load('dispersal3_density_prey.mat');
% load('dispersal3_density_predator.mat');

% --- with adaptation, without dispersal
% load('dispersal4.mat');
% load('dispersal4_density_prey.mat');
% load('dispersal4_density_predator.mat');

% Containers (one 29x29 regime matrix per patch)
M              = cell(15, 1);
Density_prey   = cell(15, 1);  %#ok<NASGU> % kept for compatibility (unused here)
Density_predator = cell(15, 1); %#ok<NASGU> % kept for compatibility (unused here)

% Parameter grids
Topt_x = 12:0.5:26;
Topt_y = 12:0.5:26;
T_initial = 12:1:26;  % z-levels for the stacked shelves

% Regions in T(0)
LE = 12:1:15;  % Leading Edge
TC = 16:1:20;  % The Core
TE = 21:1:26;  % Trailing Edge

% Build M{k} from R for each patch k
for k = 1:15
    Mk = zeros(29, 29);
    for i = 1:29
        for j = 1:29
            Mk(i, j) = R{i, j}(k);
        end
    end
    M{k} = Mk;
end

toc;

% ======================================================================
% Plotting
% ======================================================================

% Discrete regime colormap (kept identical to your palette)
%   0 -> red, 1 -> blue, 2 -> green, 3 -> yellow
color_map_pastel = [255, 102, 102;   % 0
                    102, 178, 255;   % 1
                    153, 255, 153;   % 2
                    255, 255, 102];  % 3
color_map_pastel = color_map_pastel / 255;

% (Defined but unused palettes kept for completeness)
color_map_pastel2 = [153, 255, 153;   % green for 2
                     255, 255, 102] / 255; % yellow for 3              %#ok<NASGU>
color_map_pastel3 = [153, 255, 153] / 255;                           %#ok<NASGU>

colormap(color_map_pastel);
contourLevels = [0, 1, 2, 3];   % discrete levels

% Data grid
[X, Y] = meshgrid(Topt_x, Topt_y);

% ---------------------------
% Figure 1: Leading Edge shelves (T(0) = 12..15)
% ---------------------------
figure(1);
for p1 = 1:4
    [~, h] = contourf(X, Y, M{p1}', contourLevels, 'LineStyle', 'none');
    view(3);
    colormap(color_map_pastel);
    h.ContourZLevel = T_initial(p1);                         % place at z = T(0)

    xlabel('$T_{opt,x}$', 'Interpreter', 'latex', 'FontSize', 30);
    ylabel('$T_{opt,y}$', 'Interpreter', 'latex', 'FontSize', 30);
    zlabel('$T(0)$',      'Interpreter', 'latex', 'FontSize', 24);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 30);

    xlim([12, 26]); ylim([12, 26]); zlim([min(LE), max(LE)]);
    xticks([12, 14, 16, 18, 20, 22, 24, 26]);
    yticks([12, 14, 16, 18, 20, 22, 24, 26]);
    zticks([12, 13, 14, 15]);

    hold on;
    % thin square frame on the current z-shelf
    x_square = [12, 26, 26, 12];
    y_square = [12, 12, 26, 26];
    z_square = [15, 15, 15, 15];
    patch(x_square, y_square, z_square, 'k', 'FaceAlpha', 0, 'LineWidth', 0.0001);
end

% ---------------------------
% Figure 2: Core shelves (T(0) = 16..20)
% ---------------------------
figure(2);
for p2 = 5:9
    [~, h] = contourf(X, Y, M{p2}', contourLevels, 'LineStyle', 'none');
    view(3);
    colormap(color_map_pastel);
    h.ContourZLevel = T_initial(p2);

    xlabel('$T_{opt,x}$', 'Interpreter', 'latex', 'FontSize', 30);
    ylabel('$T_{opt,y}$', 'Interpreter', 'latex', 'FontSize', 30);
    zlabel('$T(0)$',      'Interpreter', 'latex', 'FontSize', 30);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 30);

    xlim([12, 26]); ylim([12, 26]); zlim([min(TC), max(TC)]);
    xticks([12, 14, 16, 18, 20, 22, 24, 26]);
    yticks([12, 14, 16, 18, 20, 22, 24, 26]);
    zticks([16, 17, 18, 19, 20]);

    hold on;
    x_square2 = [12, 26, 26, 12];
    y_square2 = [12, 12, 26, 26];
    z_square2 = [20, 20, 20, 20];
    patch(x_square2, y_square2, z_square2, 'r', 'FaceAlpha', 0, 'LineWidth', 0.0001);
end
view(60, 15);

% ---------------------------
% Figure 3: Trailing Edge shelves (T(0) = 21..26)
% ---------------------------
figure(3);
for p3 = 10:15
    [~, h] = contourf(X, Y, M{p3}', contourLevels, 'LineStyle', 'none');
    view(3);
    colormap(color_map_pastel);
    h.ContourZLevel = T_initial(p3);

    xlabel('$T_{opt,x}$', 'Interpreter', 'latex', 'FontSize', 30);
    ylabel('$T_{opt,y}$', 'Interpreter', 'latex', 'FontSize', 30);
    zlabel('$T(0)$',      'Interpreter', 'latex', 'FontSize', 30);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 30);

    xlim([12, 26]); ylim([12, 26]); zlim([min(TE), max(TE)]);
    xticks([12, 14, 16, 18, 20, 22, 24, 26]);
    yticks([12, 14, 16, 18, 20, 22, 24, 26]);
    zticks([21, 22, 23, 24, 25, 26]);

    hold on;
    x_square = [12, 26, 26, 12];
    y_square = [12, 12, 26, 26];
    z_square = [26, 26, 26, 26];
    patch(x_square, y_square, z_square, 'k', 'FaceAlpha', 0, 'LineWidth', 0.0001);
end
view(60, 15);

% ----------------------------------------------------------------------
% Optional zoom example (kept commented)
% ----------------------------------------------------------------------
% figure(4)
% [X, Y] = meshgrid(Topt_x, Topt_y);
% contourf(X, Y, M[5]', 2000, 'LineStyle', 'none');
% colormap(color_map_pastel);
% ax = gca; ax.FontSize = 20;
% xlim([15, 19]); ylim([15, 19]); axis square;
% xticks([15, 16, 17, 18, 19]); yticks([15, 16, 17, 18, 19]);

% ----------------------------------------------------------------------
% Full sweep across all T(0) shelves (kept commented)
% ----------------------------------------------------------------------
% figure(5);
% for p4 = 1:length(T_initial)
%     [~, h] = contourf(X, Y, M{p4}', contourLevels, 'LineStyle', 'none');
%     view(3);
%     colormap(color_map_pastel);
%     h.ContourZLevel = T_initial(p4);
%     xlabel('$T_{opt,x}$', 'Interpreter', 'latex', 'FontSize', 24);
%     ylabel('$T_{opt,y}$', 'Interpreter', 'latex', 'FontSize', 24);
%     zlabel('$T(0)$',      'Interpreter', 'latex', 'FontSize', 24);
%     set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 20);
%     xlim([15, 19]); ylim([15, 19]);
%     zlim([min(T_initial), max(T_initial)]);
%     hold on;
% end

