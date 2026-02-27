clc
close all
clear all
tic;

% ======================================================================
% This script computes the final densities in each patch and produces:
%   (a) a Poincaré map sequence (prey values at predator crossings),
%   (b) a prey time series (patch 1),
%   (c) a predator time series (patch 1).
%
% NOTE: Behavior and outputs are unchanged. Only comments/wording improved.
% ======================================================================

format long
N = 15;              % number of patches
umbral1 = 1e-5;      % numerical threshold #1 (extinction cutoff)
umbral2 = 1;         % numerical threshold #2 (oscillation width threshold)

Ax = zeros(N);
Ay = zeros(N);
for k = 1:N
    Ax(k,  k+1) = 0.0001;  Ax(k+1, k) = 0.0001;
    Ay(k,  k+1) = 0.0001;  Ay(k+1, k) = 0.0001;
end

% ---------------------------
% Parameters (per patch)
% ---------------------------
bmax   = 0.5  * ones(1,N);  % prey: max birth rate
theta  = 5    * ones(1,N);  % prey: breadth of birth-rate function
m0     = 0.1  * ones(1,N);  % prey: mortality at reference temperature
alpha  = 0.01 * ones(1,N);  % prey: temperature sensitivity in mortality
gamma  = 0.0001*ones(1,N);  % prey: warming adjustment in mortality (tiny)
c      = 0.01 * ones(1,N);  % prey: intraspecific competition coefficient

% Prey initial thermal optimum (Topt_x_0)
Topt_x_0 = [18 18 18 18 18 18 18 18 18 18 18 18 18 18 18];

mu     = 3    * ones(1,N);  % prey: trait plasticity
epsilon= 0.03 * ones(1,N);  % warming rate
Gx     = 0.0  * ones(1,N);  % prey: evolutionary speed

amax   = 0.5  * ones(1,N);  % predator: maximum attack rate
phi    = 0.01 * ones(1,N);  % predator: temperature sensitivity (mortality)
h_opt  = 0.5  * ones(1,N);  % predator: initial handling time
p      = 0.1  * ones(1,N);  % predator: conversion coefficient
q0     = 0.01 * ones(1,N);  % predator: mortality at reference temperature
delta  = 0.0001*ones(1,N);  % predator: warming adjustment in mortality (tiny)
beta   = 0.01 * ones(1,N);  % predator: temperature sensitivity (mortality)
sigma  = 3    * ones(1,N);  % predator: breadth of attack-rate function

% Predator initial thermal optimum (Topt_y_0)
Topt_y_0 = [16 16 16 16 16 16 16 16 16 16 16 16 16 16 16];

eta    = 3    * ones(1,N);  % predator: trait plasticity
Gy     = 0.0  * ones(1,N);  % predator: evolutionary speed

% Pack parameters for the RHS function
P = [bmax theta m0 alpha gamma c Topt_x_0 mu epsilon Gx ...
     amax phi h_opt p q0 delta beta sigma Topt_y_0 eta Gy];

% ---------------------------
% Initial conditions
% State order per patch i: [prey_i, preyTrait_i, pred_i, predTrait_i, Tmean_i]
% ---------------------------
x1 = 20*ones(1,N);                 % prey density
x2 =  0*ones(1,N);                 % prey trait
x3 = 10*ones(1,N);                 % predator density
x4 =  0*ones(1,N);                 % predator trait
x5 = 12:(12+N-1);                  % initial mean habitat temperature

x0 = [];
for l = 1:N
    x0 = [x0, x1(l), x2(l), x3(l), x4(l), x5(l)]; %#ok<AGROW>
end

% ---------------------------
% ODE integration (ode45, as in original)
% ---------------------------
t_custom = linspace(0, 5000, 1000);
options  = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
[tv, Yv] = ode45(@(t, Y) model_rhs(t, Y, P), t_custom, x0, options);

% Post-process: enforce non-negativity and small-threshold extinction
Yv(Yv < 0)       = 0;
Yv(Yv < umbral1) = 0;

% ======================================================================
% POINCARÉ MAP
%   P_fixed: prey level for prey-section map
%   D_fixed: predator level for predator-section map
%   (Here the code collects both sequences, as in the original script.)
% ======================================================================

% Parameters
P_fixed  = 2;     % prey fixed level   (for Poincaré map wrt prey)
D_fixed  = 3;     % predator fixed level (for Poincaré map wrt predator)
tolerance = 1e-3; % tolerance for crossing detection (currently unused)

% Sequences to store crossing values
D_poincare = [];  % predator values when prey crosses P_fixed
P_poincare = [];  % prey values when predator crosses D_fixed

% Predator crossings of D = D_fixed -> store prey values (P_poincare)
for i = 1:length(Yv)-1
    if (Yv(i,3) < D_fixed && Yv(i+1,3) > D_fixed) || (Yv(i,3) > D_fixed && Yv(i+1,3) < D_fixed)
        % Linear interpolation to estimate prey at the crossing time
        P_interp = interp1(Yv(i:i+1,3), Yv(i:i+1,1), D_fixed);
        P_poincare = [P_poincare; P_interp]; %#ok<AGROW>
    end
end

% Prey crossings of P = P_fixed -> store predator values (D_poincare)
for i = 1:length(Yv)-1
    if (Yv(i,1) < P_fixed && Yv(i+1,1) > P_fixed) || (Yv(i,1) > P_fixed && Yv(i+1,1) < P_fixed)
        % Linear interpolation to estimate predator at the crossing time
        D_interp = interp1(Yv(i:i+1,1), Yv(i:i+1,3), P_fixed);
        D_poincare = [D_poincare; D_interp]; %#ok<AGROW>
    end
end

% ---------------------------
% Plot: Poincaré map + time series
% ---------------------------
figure;

% panel (a): Poincaré sequence (prey at predator crossings)
subplot(1,3,1)
scatter(1:length(P_poincare), P_poincare, 'filled', 'MarkerFaceColor', 'k', 'SizeData', 40);
xlabel({'Crossing number'}, 'Interpreter', 'latex');
ylabel({'Prey density'},   'Interpreter', 'latex');
xlim([0, 40]);
xticks([0, 10, 20, 30, 40]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 24);
grid on; box on;
text(-0.2, 1, 'a)', 'Units', 'normalized', 'FontSize', 24, 'Interpreter', 'latex');

% panel (b): prey time series (patch 1)
subplot(1,3,2), plot(tv, Yv(:,1), 'LineWidth', 2, 'Color', 'k')
xlabel({'Time'}, 'Interpreter', 'latex', 'FontSize', 24);
ylabel({'Prey density'}, 'Interpreter', 'latex', 'FontSize', 24);
xlim([0, 5000]); ylim([0, 60]);
xticks([0, 2500, 5000]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 24);
text(-0.2, 1, 'b)', 'Units', 'normalized', 'FontSize', 24, 'Interpreter', 'latex');

% panel (c): predator time series (patch 1)
subplot(1,3,3), plot(tv, Yv(:,3), 'LineWidth', 2, 'Color', 'k');
xlabel({'Time'}, 'Interpreter', 'latex', 'FontSize', 24);
ylabel({'Predator density'}, 'Interpreter', 'latex', 'FontSize', 24);
xlim([0, 5000]);
xticks([0, 2500, 5000]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 24);
text(-0.2, 1, 'c)', 'Units', 'normalized', 'FontSize', 24, 'Interpreter', 'latex');

% ======================================================================
% EXTINCTION RISK (kept exactly as in your original script)
% ======================================================================
[m1, m2] = size(Yv);
extinction_count = zeros(m2, 1);

for i2 = 1:m2
    for i1 = 1:m1
        if Yv(i1, i2) == 0
            extinction_count(i2) = extinction_count(i2) + 1;
        end
    end
end

for i3 = 1:N
    extinction_count_prey(i3)     = extinction_count(5*i3-4,:);
    extinction_count_predator(i3) = extinction_count(5*i3-2,:);
end

Probability_ext_prey     = extinction_count_prey./m1;
Probability_ext_predator = extinction_count_predator./m1;

% ======================================================================
% SCENARIO CLASSIFICATION (kept exactly as in your original script)
% ======================================================================
R1 = zeros(1,N);
for l1 = 1:N
    if numel(Yv) >= 501
        Topt_x_end(l1) = mu(l1)*Yv(end,5*l1-3) + Topt_x_0(l1);
        Topt_y_end(l1) = eta(l1)*Yv(end,5*l1-1) + Topt_y_0(l1);

        total_x(l1) = mean(Yv(end-100:end, 5*l1-4));
        total_y(l1) = mean(Yv(end-100:end, 5*l1-2));

        max_value_x(l1) = max(Yv(end-100:end, 5*l1-4));
        max_value_y(l1) = max(Yv(end-100:end, 5*l1-2));

        min_value_x(l1) = min(Yv(end-100:end, 5*l1-4));
        min_value_y(l1) = min(Yv(end-100:end, 5*l1-2));

        metric1_x(l1) = abs(total_x(l1) - Yv(end, 5*l1-4));
        metric1_y(l1) = abs(total_y(l1) - Yv(end, 5*l1-2));

        metric2_x(l1) = abs(max_value_x(l1) - min_value_x(l1));
        metric2_y(l1) = abs(max_value_y(l1) - min_value_y(l1));

        metric3_x(l1) = abs(max_value_x(l1) - Yv(end, 5*l1-4));
        metric3_y(l1) = abs(max_value_y(l1) - Yv(end, 5*l1-2));
    else
        total_x(l1) = NaN;  total_y(l1) = NaN;
        max_value_x(l1) = NaN; max_value_y(l1) = NaN;
        min_value_x(l1) = NaN; min_value_y(l1) = NaN;
        metric1_x(l1) = NaN;   metric1_y(l1) = NaN;
        metric2_x(l1) = NaN;   metric2_y(l1) = NaN;
        metric3_x(l1) = NaN;   metric3_y(l1) = NaN;
    end

    if (metric1_x(l1) > umbral1 && metric2_x(l1) > umbral2) || ...
       (metric1_y(l1) > umbral1 && metric2_y(l1) > umbral2) || ...
       (metric1_x(l1) > umbral1 && metric3_x(l1) > 0.1)     || ...
       (metric1_y(l1) > umbral1 && metric3_y(l1) > 0.1)
        R1(l1) = 3;  % persistence with oscillation
    elseif ((metric1_x(l1) < umbral1 && metric1_y(l1) < umbral1) || ...
            (metric2_x(l1) < umbral2 && metric2_y(l1) < umbral2)) && ...
            Yv(end,5*l1-4) > umbral1 && Yv(end,5*l1-2) > umbral1
        R1(l1) = 2;  % persistence without oscillation
    elseif ((metric1_x(l1) < umbral1 && metric1_y(l1) < umbral1) || ...
            (metric2_x(l1) < umbral2 && metric2_y(l1) < umbral2)) && ...
            Yv(end,5*l1-4) > umbral1 && Yv(end,5*l1-2) < umbral1
        R1(l1) = 1;  % prey-only persistence
    elseif ((metric1_x(l1) < umbral1 && metric1_y(l1) < umbral1) || ...
            (metric2_x(l1) < umbral2 && metric2_y(l1) < umbral2)) && ...
            (Yv(end,5*l1-4) < umbral1 && Yv(end,5*l1-2) < umbral1)
        R1(l1) = 0;  % extinction
    end
end

R1  % (printed as in original)

% Keep the following commented blocks exactly as in the original script
% (phase portrait and GIF maker), since you said not to change behavior.

% % Phase portrait (optional)
% % figure(4);
% % plot(Yv(:,1), Yv(:,3), 'LineWidth', 1.5, 'Color', 'k');
% % xlabel('x'); ylabel('y');
% % set(gca, 'FontSize', 16); grid on;

% % GIF maker (optional)
% % nFrames = length(tv);
% % figure; axis tight manual;
% % filename = 'phase_portrait.gif';
% % for mm = 1:nFrames
% %     plot(Yv(1:mm,1), Yv(1:mm,3), 'LineWidth', 1.5, 'Color', 'k');
% %     xlabel('x'); ylabel('y'); set(gca, 'FontSize', 16); grid on;
% %     frame = getframe(gcf); im = frame2im(frame);
% %     [imind, cm] = rgb2ind(im, 256);
% %     if mm == 1
% %         imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.1);
% %     else
% %         imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.1);
% %     end
% % end

toc;
