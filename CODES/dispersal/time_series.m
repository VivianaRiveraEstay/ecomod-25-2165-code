%======================================================================
% Time series under warming (predator–prey with traits across N patches)
% - Integrates the system across N patches
% - Plots time series of prey/predator densities by region (LE/Core/TE)
% - Plots time series of prey/predator trait values by region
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
N = 15;              % number of patches
threshold_min = 1e-5;  % numerical extinction threshold
amp_threshold  = 1;    % (unused in this plotting script)

% Dispersal adjacency (kept here if used inside model_rhs)
Ax = zeros(N);
Ay = zeros(N);
for k = 1:N
    Ax(k,k+1) = 0.0;
    Ax(k+1,k) = 0.0;

    Ay(k,k+1) = 0.0;
    Ay(k+1,k) = 0.0;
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
% Prey thermal optimum per patch (example, heterogeneous)
Topt_x_0 = [14 14 14 14 18 18 18 18 18 23 23 23 23 23 23];
mu     = 3    * ones(1,N);  % prey trait plasticity
epsilon= 0.03 * ones(1,N);  % warming rate (e.g., 0.02–0.04)
Gx     = 0.01  * ones(1,N);  % prey evolutionary speed (no adaptation when Gx=0)

amax   = 0.5  * ones(1,N);  % predator max attack rate      [0.3,0.5]
phi    = 0.01 * ones(1,N);  % temperature sensitivity (predator mortality)
h_opt  = 0.5  * ones(1,N);  % handling time (initial)
p      = 0.1  * ones(1,N);  % conversion coefficient
q0     = 0.01 * ones(1,N);  % predator mortality at ref. temperature
delta  = 0.0001*ones(1,N);  % warming adjustment on predator mortality
beta   = 0.01 * ones(1,N);  % temperature sensitivity (predator mortality)
sigma  = 3    * ones(1,N);  % breadth of attack-rate function
% Predator thermal optimum per patch (example, heterogeneous)
Topt_y_0 = [13 13 13 13 16 16 16 16 16 21 21 21 21 21 21];
eta    = 3    * ones(1,N);  % predator trait plasticity
Gy     = 0.01  * ones(1,N);  % predator evolutionary speed (no adaptation when Gy=0)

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
Tmean0     = 12:(12+N-1);    % initial mean habitat temperature per patch

x0 = [];
for l = 1:N
    x0 = [x0, prey0(l), preyTrait0(l), pred0(l), predTrait0(l), Tmean0(l)]; %#ok<AGROW>
end

% -----------------------
% ODE integration
% -----------------------
t_custom = linspace(0, 5000, 1000);
options  = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[tv, Yv] = ode45(@(t, Y) model_rhs(t, Y, P), t_custom, x0, options);

% Enforce non-negativity and numerical extinction
Yv(Yv < 0)               = 0;
Yv(Yv < threshold_min)   = 0;

% -----------------------
% PLOTS — densities over time
% -----------------------
figure(1); % Densities
% Leading Edge (patches 1–4)
subplot(2,3,1);
plot(tv, Yv(:,1),  'LineWidth', 2); hold on;  % patch 1 prey
plot(tv, Yv(:,6),  'LineWidth', 2);           % patch 2 prey
plot(tv, Yv(:,11), 'LineWidth', 2);           % patch 3 prey
plot(tv, Yv(:,16), 'LineWidth', 2);           % patch 4 prey
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Prey density','Interpreter','latex','FontSize',24);
legend({'Patch 1','Patch 2','Patch 3','Patch 4'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,60]);
title('Leading Edge','Interpreter','latex','FontSize',14);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

% Core (patches 5–9)
subplot(2,3,2);
plot(tv, Yv(:,21),'LineWidth',2); hold on;    % patch 5 prey
plot(tv, Yv(:,26),'LineWidth',2);             % patch 6 prey
plot(tv, Yv(:,31),'LineWidth',2);             % patch 7 prey
plot(tv, Yv(:,36),'LineWidth',2);             % patch 8 prey
plot(tv, Yv(:,41),'LineWidth',2);             % patch 9 prey
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Prey density','Interpreter','latex','FontSize',24);
legend({'Patch 5','Patch 6','Patch 7','Patch 8','Patch 9'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,60]);
title('Core','Interpreter','latex','FontSize',14);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

% Trailing Edge (patches 10–15)
subplot(2,3,3);
plot(tv, Yv(:,46),'LineWidth',2); hold on;    % patch 10 prey
plot(tv, Yv(:,51),'LineWidth',2);             % patch 11 prey
plot(tv, Yv(:,56),'LineWidth',2);             % patch 12 prey
plot(tv, Yv(:,61),'LineWidth',2);             % patch 13 prey
plot(tv, Yv(:,66),'LineWidth',2);             % patch 14 prey
plot(tv, Yv(:,71),'LineWidth',2);             % patch 15 prey
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Prey density','Interpreter','latex','FontSize',24);
legend({'Patch 10','Patch 11','Patch 12','Patch 13','Patch 14','Patch 15'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,60]);
title('Trailing Edge','Interpreter','latex','FontSize',14);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

% Predator densities
subplot(2,3,4);
plot(tv, Yv(:,3),'LineWidth',2); hold on;     % patch 1 pred
plot(tv, Yv(:,8),'LineWidth',2);              % patch 2 pred
plot(tv, Yv(:,13),'LineWidth',2);             % patch 3 pred
plot(tv, Yv(:,18),'LineWidth',2);             % patch 4 pred
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Predator density','Interpreter','latex','FontSize',24);
legend({'Patch 1','Patch 2','Patch 3','Patch 4'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); xticks([0,2500,5000]);
set(gca,'TickLabelInterpreter','latex','FontSize',24);

subplot(2,3,5);
plot(tv, Yv(:,23),'LineWidth',2); hold on;    % patch 5 pred
plot(tv, Yv(:,28),'LineWidth',2);             % patch 6 pred
plot(tv, Yv(:,33),'LineWidth',2);             % patch 7 pred
plot(tv, Yv(:,38),'LineWidth',2);             % patch 8 pred
plot(tv, Yv(:,43),'LineWidth',2);             % patch 9 pred
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Predator density','Interpreter','latex','FontSize',24);
legend({'Patch 5','Patch 6','Patch 7','Patch 8','Patch 9'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); xticks([0,2500,5000]);
set(gca,'TickLabelInterpreter','latex','FontSize',24);

subplot(2,3,6);
plot(tv, Yv(:,48),'LineWidth',2); hold on;    % patch 10 pred
plot(tv, Yv(:,53),'LineWidth',2);             % patch 11 pred
plot(tv, Yv(:,58),'LineWidth',2);             % patch 12 pred
plot(tv, Yv(:,63),'LineWidth',2);             % patch 13 pred
plot(tv, Yv(:,68),'LineWidth',2);             % patch 14 pred
plot(tv, Yv(:,73),'LineWidth',2);             % patch 15 pred
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Predator density','Interpreter','latex','FontSize',24);
legend({'Patch 10','Patch 11','Patch 12','Patch 13','Patch 14','Patch 15'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); xticks([0,2500,5000]);
set(gca,'TickLabelInterpreter','latex','FontSize',24);

% -----------------------
% PLOTS — trait values over time
% -----------------------
figure(2); % Traits
% Prey traits
subplot(2,3,1);
plot(tv, Yv(:,2),'LineWidth',2); hold on;     % patch 1 prey trait
plot(tv, Yv(:,7),'LineWidth',2);              % patch 2
plot(tv, Yv(:,12),'LineWidth',2);             % patch 3
plot(tv, Yv(:,17),'LineWidth',2);             % patch 4
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Prey trait value','Interpreter','latex','FontSize',24);
legend({'Patch 1','Patch 2','Patch 3','Patch 4'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,1]);
title('Leading Edge','Interpreter','latex','FontSize',14);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

subplot(2,3,2);
plot(tv, Yv(:,22),'LineWidth',2); hold on;    % patch 5
plot(tv, Yv(:,27),'LineWidth',2);             % patch 6
plot(tv, Yv(:,32),'LineWidth',2);             % patch 7
plot(tv, Yv(:,37),'LineWidth',2);             % patch 8
plot(tv, Yv(:,42),'LineWidth',2);             % patch 9
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Prey trait value','Interpreter','latex','FontSize',24);
legend({'Patch 5','Patch 6','Patch 7','Patch 8','Patch 9'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,1]);
title('Core','Interpreter','latex','FontSize',14);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

subplot(2,3,3);
plot(tv, Yv(:,47),'LineWidth',2); hold on;    % patch 10
plot(tv, Yv(:,52),'LineWidth',2);             % patch 11
plot(tv, Yv(:,57),'LineWidth',2);             % patch 12
plot(tv, Yv(:,62),'LineWidth',2);             % patch 13
plot(tv, Yv(:,67),'LineWidth',2);             % patch 14
plot(tv, Yv(:,72),'LineWidth',2);             % patch 15
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Prey trait value','Interpreter','latex','FontSize',24);
legend({'Patch 10','Patch 11','Patch 12','Patch 13','Patch 14','Patch 15'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,1]);
title('Trailing Edge','Interpreter','latex','FontSize',14);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

% Predator traits
subplot(2,3,4);
plot(tv, Yv(:,4),'LineWidth',2); hold on;     % patch 1 pred trait
plot(tv, Yv(:,9),'LineWidth',2);              % patch 2
plot(tv, Yv(:,14),'LineWidth',2);             % patch 3
plot(tv, Yv(:,19),'LineWidth',2);             % patch 4
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Predator trait value','Interpreter','latex','FontSize',24);
legend({'Patch 1','Patch 2','Patch 3','Patch 4'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,1]);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

subplot(2,3,5);
plot(tv, Yv(:,24),'LineWidth',2); hold on;    % patch 5
plot(tv, Yv(:,29),'LineWidth',2);             % patch 6
plot(tv, Yv(:,34),'LineWidth',2);             % patch 7
plot(tv, Yv(:,39),'LineWidth',2);             % patch 8
plot(tv, Yv(:,44),'LineWidth',2);             % patch 9
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Predator trait value','Interpreter','latex','FontSize',24);
legend({'Patch 5','Patch 6','Patch 7','Patch 8','Patch 9'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,1]);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

subplot(2,3,6);
plot(tv, Yv(:,49),'LineWidth',2); hold on;    % patch 10
plot(tv, Yv(:,54),'LineWidth',2);             % patch 11
plot(tv, Yv(:,59),'LineWidth',2);             % patch 12
plot(tv, Yv(:,64),'LineWidth',2);             % patch 13
plot(tv, Yv(:,69),'LineWidth',2);             % patch 14
plot(tv, Yv(:,74),'LineWidth',2);             % patch 15
xlabel('Time','Interpreter','latex','FontSize',24);
ylabel('Predator trait value','Interpreter','latex','FontSize',24);
legend({'Patch 10','Patch 11','Patch 12','Patch 13','Patch 14','Patch 15'},'Interpreter','latex','FontSize',14);
xlim([0,5000]); ylim([0,1]);
xticks([0,2500,5000]); set(gca,'TickLabelInterpreter','latex','FontSize',24);

toc;

