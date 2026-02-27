%======================================================================
% Mean population density & extinction risk across patches under warming
% Predator–prey eco-evolutionary model with traits (N patches)
%
% This script:
%   1) Builds parameters and initial conditions.
%   2) Integrates the ODE system (model_rhs.m) with ode45.
%   3) Enforces non-negativity and a small extinction threshold.
%   4) Computes extinction probabilities (PoE) per patch for prey/predator.
%   5) Classifies per-patch outcomes R1 ∈ {0,1,2,3}:
%        0 = extinction (both), 1 = prey-only, 2 = coexistence (non-osc),
%        3 = coexistence (oscillatory)
%   6) Computes late-time mean densities and plots:
%        (A) Mean densities vs. initial habitat temperature
%        (B) PoE vs. initial habitat temperature
%
% Dependency: model_rhs.m  (RHS for ode45)
% Anonymous for double-anonymized peer review
%======================================================================

clc;
close all;
clear all; %#ok<CLALL>
tic;

format long;

% -----------------------
% Model / grid settings
% -----------------------
N = 15;                   % number of patches
threshold_min = 1e-5;     % numerical extinction threshold
amp_threshold  = 1;       % amplitude threshold for oscillation detection

% Optional dispersal adjacency (kept for compatibility if used in model_rhs)
Ax = zeros(N); Ay = zeros(N);
for k = 1:N
    Ax(k,k+1) = 0.1;  Ax(k+1,k) = 0.1;
    Ay(k,k+1) = 0.1;  Ay(k+1,k) = 0.1;
end

% -----------------------
% Parameters (per patch)
% -----------------------
bmax   = 0.5  * ones(1,N);  % prey max birth rate           [0,1]
theta  = 5    * ones(1,N);  % breadth of birth-rate function [1,5]
m0     = 0.1  * ones(1,N);  % prey mortality at ref. temperature
alpha  = 0.01 * ones(1,N);  % temperature sensitivity (prey mortality)
gamma  = 0.0001*ones(1,N);  % warming adjustment on prey mortality (tiny)
c      = 0.01 * ones(1,N);  % intraspecific competition coefficient
Topt_x_0 = 18 * ones(1,N);  % prey thermal optimum (initial)
mu     = 3    * ones(1,N);  % prey trait plasticity
epsilon= 0.03 * ones(1,N);  % warming rate (e.g., 0.02–0.04)
Gx     = 0.01 * ones(1,N);  % prey evolutionary speed (no adaptation when Gx=0)

amax   = 0.5  * ones(1,N);  % predator max attack rate
phi    = 0.01 * ones(1,N);  % temperature sensitivity (predator mortality)
h_opt  = 0.5  * ones(1,N);  % handling time (initial)
p      = 0.1  * ones(1,N);  % conversion coefficient
q0     = 0.01 * ones(1,N);  % predator mortality at ref. temperature
delta  = 0.0001*ones(1,N);  % warming adjustment on predator mortality (tiny)
beta   = 0.01 * ones(1,N);  % temperature sensitivity (predator mortality)
sigma  = 3    * ones(1,N);  % breadth of attack-rate function
Topt_y_0 = 16 * ones(1,N);  % predator thermal optimum (initial)
eta    = 3    * ones(1,N);  % predator trait plasticity
Gy     = 0.01 * ones(1,N);  % predator evolutionary speed (no adaptation when Gy=0)

% Pack parameters for RHS
P = [bmax theta m0 alpha gamma c Topt_x_0 mu epsilon Gx ...
     amax phi h_opt p q0 delta beta sigma Topt_y_0 eta Gy];

% -----------------------
% Initial conditions
% -----------------------
prey0      = 20*ones(1,N);
preyTrait0 = 0*ones(1,N);
pred0      = 10*ones(1,N);
predTrait0 = 0*ones(1,N);
Tmean0     = 12:(12+N-1);     % initial mean habitat temperature per patch

x0 = [];
for l = 1:N
    x0 = [x0, prey0(l), preyTrait0(l), pred0(l), predTrait0(l), Tmean0(l)]; %#ok<AGROW>
end

% -----------------------
% ODE integration
% -----------------------
t_custom = linspace(0, 5000, 1000);
options  = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
[tv, Yv] = ode45(@(t, Y) model_rhs(t, Y, P), t_custom, x0, options);

% Enforce non-negativity and extinction threshold
Yv(Yv < 0)             = 0;
Yv(Yv < threshold_min) = 0;

% -----------------------
% Extinction probabilities (PoE) per patch
% -----------------------
[m1, m2] = size(Yv);
extinction_count = zeros(m2, 1);
for j = 1:m2
    % count how many time points hit exactly 0 after thresholding
    extinction_count(j) = sum(Yv(:, j) == 0);
end

ext_prey     = zeros(1,N);
ext_pred     = zeros(1,N);
for i = 1:N
    ext_prey(i) = extinction_count(5*i - 4);
    ext_pred(i) = extinction_count(5*i - 2);
end

Probability_ext_prey     = ext_prey ./ m1;     % PoE (prey)
Probability_ext_predator = ext_pred ./ m1;     % PoE (predator)

% -----------------------
% Persistence classification per patch (R1)
% R1 ∈ {0,1,2,3}:
%   0 = extinction (both)
%   1 = prey-only persistence
%   2 = coexistence, non-oscillatory
%   3 = coexistence, oscillatory
% Also compute late-time means used for the left panel
% -----------------------
R1    = zeros(1,N);
xmean = zeros(1,N);  % mean prey density (late)
ymean = zeros(1,N);  % mean predator density (late)

if numel(Yv) >= 501
    Y_end300 = Yv(end-299:end,:);  % longer window for oscillatory cases
    Y_end200 = Yv(end-199:end,:);  % shorter terminal window
    Y_end100 = Yv(end-100:end,:);  % stats window for oscillation metrics

    for i = 1:N
        % Recent stats (prey idx: 5*i-4, pred idx: 5*i-2)
        px = Y_end100(:, 5*i - 4);  py = Y_end100(:, 5*i - 2);
        mpx = mean(px);             mpy = mean(py);
        maxx = max(px); minx = min(px);
        maxy = max(py); miny = min(py);

        dx1 = abs(mpx - Yv(end, 5*i - 4));
        dy1 = abs(mpy - Yv(end, 5*i - 2));
        dx2 = abs(maxx - minx);
        dy2 = abs(maxy - miny);
        dx3 = abs(maxx - Yv(end, 5*i - 4));
        dy3 = abs(maxy - Yv(end, 5*i - 2));

        if (dx1>threshold_min && dx2>amp_threshold) || ...
           (dy1>threshold_min && dy2>amp_threshold) || ...
           (dx1>threshold_min && dx3>0.1) || ...
           (dy1>threshold_min && dy3>0.1)
            R1(i) = 3;   % oscillatory coexistence
        elseif ((dx1<threshold_min && dy1<threshold_min) || ...
                (dx2<amp_threshold && dy2<amp_threshold)) && ...
                Yv(end,5*i-4) > threshold_min && Yv(end,5*i-2) > threshold_min
            R1(i) = 2;   % coexistence, non-oscillatory
        elseif ((dx1<threshold_min && dy1<threshold_min) || ...
                (dx2<amp_threshold && dy2<amp_threshold)) && ...
                Yv(end,5*i-4) > threshold_min && Yv(end,5*i-2) < threshold_min
            R1(i) = 1;   % prey-only
        elseif ((dx1<threshold_min && dy1<threshold_min) || ...
                (dx2<amp_threshold && dy2<amp_threshold)) && ...
               (Yv(end,5*i-4) < threshold_min && Yv(end,5*i-2) < threshold_min)
            R1(i) = 0;   % extinction (both)
        end

        % Late-time mean densities for plotting:
        if R1(i) == 3
            xmean(i) = mean(Y_end300(:, 5*i - 4));  % prey (oscillatory ⇒ longer window)
            ymean(i) = mean(Y_end300(:, 5*i - 2));  % predator
        else
            xmean(i) = mean(Y_end200(:, 5*i - 4));  % prey
            ymean(i) = mean(Y_end200(:, 5*i - 2));  % predator
        end
    end
else
    % Not enough points; mark as NaN
    R1(:)    = NaN;
    xmean(:) = NaN;
    ymean(:) = NaN;
end

% -----------------------
% PLOTS
% Left: mean densities vs. initial mean habitat temperature (Tmean0)
% Right: PoE vs. initial mean habitat temperature
% -----------------------
figure(5);

% --- Left panel: mean densities
subplot(1,2,1);
% reference lines for Topt
line([18, 18], [0, 20], 'Color', [0.8, 0.1, 0.1], 'LineStyle','-',  'LineWidth',2); hold on;
line([16, 16], [0, 20], 'Color', [0.8, 0.1, 0.1], 'LineStyle','--', 'LineWidth',2); hold on;

plot(Tmean0, xmean, '.', 'LineWidth',2, 'MarkerSize',20, 'Color','k'); hold on; % prey
plot(Tmean0, ymean, 'o', 'LineWidth',2, 'Color','k');                            % predator
set(gca, 'TickLabelInterpreter','latex', 'FontSize',30);
xlabel('Initial mean habitat temperature','Interpreter','latex');
ylabel('Mean population density','Interpreter','latex');
xlim([Tmean0(1), Tmean0(end)]);
ylim([0, 15]);
xticks(12:2:26);
% background regions
fill([12 15 15 12],[0 0 15 15],[0.5 0.7 0.9],'FaceAlpha',0.3,'EdgeColor','none'); % LE
fill([15 20 20 15],[0 0 15 15],[0.5 0.8 0.5],'FaceAlpha',0.3,'EdgeColor','none'); % Core
fill([20 26 26 20],[0 0 15 15],[0.8 0.1 0.1],'FaceAlpha',0.25,'EdgeColor','none');% TE
legend({'$T_{opt,x}$','$T_{opt,y}$','Prey','Predator','LE','TC','TE'}, ...
       'Interpreter','latex','Orientation','horizontal','FontSize',15);
box on;

% --- Right panel: probabilities of extinction
subplot(1,2,2);
line([18, 18], [0, 20], 'Color', [0.8, 0.1, 0.1], 'LineStyle','-',  'LineWidth',2); hold on;
line([16, 16], [0, 20], 'Color', [0.8, 0.1, 0.1], 'LineStyle','--', 'LineWidth',2); hold on;

plot(Tmean0, Probability_ext_prey,     '.', 'LineWidth',2, 'MarkerSize',20, 'Color','k'); hold on;
plot(Tmean0, Probability_ext_predator, 'o', 'LineWidth',2, 'Color','k');
xlabel('Initial mean habitat temperature','Interpreter','latex');
ylabel('PoE','Interpreter','latex');
xlim([Tmean0(1), Tmean0(end)]);
ylim([0, 1.5]);
xticks(12:2:26);
set(gca, 'TickLabelInterpreter','latex', 'FontSize',30);
fill([12 15 15 12],[0 0 15 15],[0.5 0.7 0.9],'FaceAlpha',0.3,'EdgeColor','none'); % LE
fill([15 20 20 15],[0 0 15 15],[0.5 0.8 0.5],'FaceAlpha',0.3,'EdgeColor','none'); % Core
fill([20 26 26 20],[0 0 15 15],[0.8 0.1 0.1],'FaceAlpha',0.25,'EdgeColor','none');% TE
legend({'$T_{opt,x}$','$T_{opt,y}$','Prey','Predator','LE','TC','TE'}, ...
       'Interpreter','latex','Orientation','horizontal','FontSize',15);
box on;

toc;
