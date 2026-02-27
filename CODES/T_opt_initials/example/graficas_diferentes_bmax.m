clc;
close all;
clear all;
tic;

% -------------------------------------------------------------------------
% Loads: parameter-sweep results for different scenarios (R1, R2, R3)
% NOTE: These .mat files are expected to define variables named R1, R2, R3
%       respectively. If they define different variable names, adjust below.
% -------------------------------------------------------------------------
load('R1_b04.mat');   % should contain variable R1
load('R1_b05.mat');   % should contain variable R2 (or rename after load)
load('R2_b06.mat');   % should contain variable R3 (or rename after load)

% -------------------------------------------------------------------------
% Reference grid lines (drawn on top of each contour)
% Only x1/y1 (vertical line at 18) and x4/y4 (horizontal line at 18) are used.
% Others are defined for convenience if you want to add more lines later.
% -------------------------------------------------------------------------
x1 = [18, 18];  y1 = [0, 22];   % vertical line at 18
x2 = [19, 19];  y2 = [0, 22];   %#ok<NASGU> % vertical line at 19 (not plotted)
x3 = [20, 20];  y3 = [0, 22];   %#ok<NASGU> % vertical line at 20 (not plotted)

x4 = [0, 22];   y4 = [18, 18];  % horizontal line at 18
x5 = [0, 22];   y5 = [19, 19];  %#ok<NASGU> % horizontal line at 19 (not plotted)
x6 = [0, 22];   y6 = [20, 20];  %#ok<NASGU> % horizontal line at 20 (not plotted)

% -------------------------------------------------------------------------
% Parameter grid (Topt ranges) used for plotting
% -------------------------------------------------------------------------
Topt_x_0_end = 22;
Topt_y_0_end = 22;

Topt_x_0 = 12:0.1:Topt_x_0_end;
Topt_y_0 = 12:0.1:Topt_y_0_end;

m1 = length(Topt_x_0); %#ok<NASGU> % not used further, kept for clarity
m2 = length(Topt_y_0); %#ok<NASGU>

% -------------------------------------------------------------------------
% Discrete colormap for region labels:
% 0 = extinction (red)
% 1 = prey only (blue)
% 2 = coexistence non-oscillatory (green)
% 3 = coexistence oscillatory (yellow)
% -------------------------------------------------------------------------
color_map_pastel = [255, 102, 102;   % red    -> 0
                    102, 178, 255;   % blue   -> 1
                    153, 255, 153;   % green  -> 2
                    255, 255, 102];  % yellow -> 3
color_map_pastel = color_map_pastel / 255;  % normalize to [0,1]

% -------------------------------------------------------------------------
% Figure 1: contour of R1 over (Topt_x_0, Topt_y_0) with guide lines
% -------------------------------------------------------------------------
figure(1);
[X, Y] = meshgrid(Topt_x_0, Topt_y_0);
contourf(X, Y, R1', 2000, 'LineStyle', 'none');
colormap(color_map_pastel);
ax = gca; ax.FontSize = 20;
xlim([12, Topt_x_0_end]);
ylim([12, Topt_y_0_end]);
axis square;
xticks([12, 14, 16, 18, 20, 22]);
yticks([12, 14, 16, 18, 20, 22]);
hold on;
plot(x1, y1, 'k-', 'LineWidth', 2);
plot(x4, y4, 'k-', 'LineWidth', 2);
set(gca, 'TickLabelInterpreter', 'latex', 'Fontsize', 20);

% -------------------------------------------------------------------------
% Figure 2: contour of R2 over (Topt_x_0, Topt_y_0) with the same guide lines
% -------------------------------------------------------------------------
figure(2);
[X, Y] = meshgrid(Topt_x_0, Topt_y_0);
contourf(X, Y, R2', 2000, 'LineStyle', 'none');
colormap(color_map_pastel);
ax = gca; ax.FontSize = 20;
xlim([12, Topt_x_0_end]);
ylim([12, Topt_y_0_end]);
axis square;
xticks([12, 14, 16, 18, 20, 22]);
yticks([12, 14, 16, 18, 20, 22]);
hold on;
plot(x1, y1, 'k-', 'LineWidth', 2);
plot(x4, y4, 'k-', 'LineWidth', 2);
set(gca, 'TickLabelInterpreter', 'latex', 'Fontsize', 20);

% -------------------------------------------------------------------------
% Figure 3: contour of R3 over (Topt_x_0, Topt_y_0) with the same guide lines
% -------------------------------------------------------------------------
figure(3);
[X, Y] = meshgrid(Topt_x_0, Topt_y_0);
contourf(X, Y, R3', 2000, 'LineStyle', 'none');
colormap(color_map_pastel);
ax = gca; ax.FontSize = 20;
xlim([12, Topt_x_0_end]);
ylim([12, Topt_y_0_end]);
axis square;
xticks([12, 14, 16, 18, 20, 22]);
yticks([12, 14, 16, 18, 20, 22]);
hold on;
plot(x1, y1, 'k-', 'LineWidth', 2);
plot(x4, y4, 'k-', 'LineWidth', 2);
set(gca, 'TickLabelInterpreter', 'latex', 'Fontsize', 20);
