% ========================================================================
% Partition of the (Topt_x_0, Topt_y_0) parameter space
% ========================================================================
% Purpose
% -------
% For a single-patch predator–prey model (RHS in `model.m`), this script
% scans the 2D space of thermal optima (Topt_x_0 for prey, Topt_y_0 for
% predator) and classifies the long-term outcome at each grid point as:
%   0 = extinction (both species)
%   1 = prey-only persistence
%   2 = coexistence (non-oscillatory)
%   3 = coexistence (oscillatory)
%
% Notes
% -----
% - Scientific logic and parameter values are unchanged; only writing/style
%   were improved for readability by editors/reviewers.
% - Requires `model.m` on the MATLAB path (signature: model(t, Y, P)).
% - You can later extend this scaffold to sweep other parameters (e.g.,
%   shape parameters of birth/attack rate, or the initial habitat temperature).
%
% Output
% ------
% - R2 : cell array of size 1 x length(x5). Each cell stores the outcome
%        matrix (codes 0..3) over the (Topt_x_0, Topt_y_0) grid for a given
%        initial habitat temperature T(0) = x5(k). (Transposed for plotting.)
% - A figure with one panel per T(0) in `x5`.
% ========================================================================

clc; close all; clear all;
tic;

format long


% ======================================================================
% Prey parameters
% ======================================================================
bmax    = 1;       % Max birth rate of prey
theta   = 5;       % Breadth of birth-rate function [1, 8]
m0      = 0.1;     % Mortality at reference temperature
alpha   = 0.01;    % Temperature sensitivity of prey mortality
gamma   = 1e-4;    % Warming-adaptation term on mortality (small)
c       = 0.01;    % Intraspecific competition coefficient (K0 ~ 90)
% Topt_x_0 is scanned below
mu      = 3;       % Prey trait plasticity 
epsilon = 0.03;    % Temperature change rate (e.g., 0.02–0.04)
Gx      = 0.0;     % Speed of prey evolution

% ======================================================================
% Predator parameters
% ======================================================================
amax   = 0.5;      % Maximum attack rate
phi    = 0.01;     % Temperature sensitivity of predator mortality 
h_opt  = 1;        % Handling time
p      = 0.1;      % Conversion coefficient
q0     = 0.01;     % Predator mortality at reference temperature
delta  = 1e-4;     % Warming-adaptation term on mortality (small)
beta   = 0.01;     % Temperature sensitivity of predator mortality
sigma  = 3;        % Breadth of attack-rate function
% Topt_y_0 is scanned below
eta    = 3;        % Predator trait plasticity
Gy     = 0.0;      % Speed of predator evolution


% ======================================================================
% Classification thresholds (kept as in original script)
% ======================================================================
umbral1 = 1e-5;    % Small density threshold
umbral2 = 1;       % Oscillation amplitude threshold

% ======================================================================
% Scan ranges for thermal optima
% ======================================================================
Topt_x_0_end = 20;
Topt_y_0_end = 20;

Topt_x_0 = 14:0.1:Topt_x_0_end;
Topt_y_0 = 14:0.1:Topt_y_0_end;

m1 = length(Topt_x_0);
m2 = length(Topt_y_0);

% ======================================================================
% Metric containers (filled after each simulation)
% ======================================================================
total_x     = zeros(m1, m2);
total_y     = zeros(m1, m2);
max_value_x = zeros(m1, m2);
max_value_y = zeros(m1, m2);
min_value_x = zeros(m1, m2);
min_value_y = zeros(m1, m2);
metric1_x   = zeros(m1, m2);   % |mean - final|
metric1_y   = zeros(m1, m2);
metric2_x   = zeros(m1, m2);   % |max - min| (amplitude)
metric2_y   = zeros(m1, m2);
metric3_x   = zeros(m1, m2);   % |max - final|
metric3_y   = zeros(m1, m2);

% ======================================================================
% Initial conditions and initial habitat temperature(s)
% ======================================================================

x1 = 20;      % prey density
x2 = 0;       % prey trait
x3 = 10;      % predator density
x4 = 0;       % predator trait
x5 = [17];    % list of initial habitat temperatures T(0)

R2 = cell(1, length(x5));   % stores one outcome matrix per T(0)
R1 = zeros(m1, m2);         % working matrix for a single T(0)

% ======================================================================
% Main loops over T(0), Topt_x, Topt_y
% ======================================================================
for k = 1:length(x5)

    % Build initial condition vector for this T(0)
    x0 = [x1, x2, x3, x4, x5(k)];

    for i = 1:m1
        for j = 1:m2

            % Parameter vector (order expected by `model.m`)
            P = [ bmax, theta, m0, alpha, gamma, c, Topt_x_0(i), mu, epsilon, Gx, ...
                  amax, phi, h_opt, p, q0, delta, beta, sigma, Topt_y_0(j), eta, Gy ];

            % -------------------------- Simulate dynamics -----------------------
            tspan   = [0 6055];
            options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
            [tv, Yv] = ode45(@(t, Y) model(t, Y, P), tspan, x0, options);

            % ------------------------ Compute tail metrics ----------------------
            if numel(Yv) >= 501
                total_x(i, j)     = mean(Yv(end-100:end, 1));
                total_y(i, j)     = mean(Yv(end-100:end, 3));
                max_value_x(i, j) = max( Yv(end-100:end, 1) );
                max_value_y(i, j) = max( Yv(end-100:end, 3) );
                min_value_x(i, j) = min( Yv(end-100:end, 1) );
                min_value_y(i, j) = min( Yv(end-100:end, 3) );

                metric1_x(i, j) = abs(total_x(i, j) - Yv(end, 1));
                metric1_y(i, j) = abs(total_y(i, j) - Yv(end, 3));
                metric2_x(i, j) = abs(max_value_x(i, j) - min_value_x(i, j));
                metric2_y(i, j) = abs(max_value_y(i, j) - min_value_y(i, j));
                metric3_x(i, j) = abs(max_value_x(i, j) - Yv(end, 1));
                metric3_y(i, j) = abs(max_value_y(i, j) - Yv(end, 3));
            else
                % Not enough points to evaluate metrics robustly
                total_x(i, j)     = NaN;  total_y(i, j)     = NaN;
                max_value_x(i, j) = NaN;  max_value_y(i, j) = NaN;
                min_value_x(i, j) = NaN;  min_value_y(i, j) = NaN;
                metric1_x(i, j)   = NaN;  metric1_y(i, j)   = NaN;
                metric2_x(i, j)   = NaN;  metric2_y(i, j)   = NaN;
                metric3_x(i, j)   = NaN;  metric3_y(i, j)   = NaN;
            end

            % --------------------------- Classification ------------------------
            % 3: persistence with oscillations
            % 2: persistence without oscillations
            % 1: prey-only persistence
            % 0: extinction (both species)
            if metric1_x(i,j)>umbral1 && metric2_x(i,j)>umbral2 || ...
               metric1_y(i,j)>umbral1 && metric2_y(i,j)>umbral2 || ...
              (metric1_x(i,j)>umbral1 && metric3_x(i,j)>0.5)   || ...
              (metric1_y(i,j)>umbral1 && metric3_y(i,j)>0.5)
                R1(i,j) = 3;
            elseif (metric1_x(i,j)<umbral1 && metric1_y(i,j)<umbral1 || ...
                    metric2_x(i,j)<umbral2 && metric2_y(i,j)<umbral2) && ...
                    Yv(end,1) > umbral1 && Yv(end,3) > umbral1
                R1(i,j) = 2;
            elseif (metric1_x(i,j)<umbral1 && metric1_y(i,j)<umbral1 || ...
                    metric2_x(i,j)<umbral2 && metric2_y(i,j)<umbral2) && ...
                    Yv(end,1) > umbral1 && Yv(end,3) < umbral1
                R1(i,j) = 1;
            elseif (metric1_x(i,j)<umbral1 && metric1_y(i,j)<umbral1 || ...
                    metric2_x(i,j)<umbral2 && metric2_y(i,j)<umbral2) && ...
                    Yv(end,1) < umbral1 && Yv(end,3) < umbral1
                R1(i,j) = 0;
            end

            clear Yv
        end
    end

    % Store (transpose kept to match plotting orientation)
    R2{k} = R1';
    clear R1
end

% ======================================================================
% Plot: partition over (Topt_x_0, Topt_y_0)
% ======================================================================

color_map_pastel = [255, 102, 102;   % Rojo -> 0 (extinction)
                    102, 178, 255;   % Azul -> 1 (prey only)
                    153, 255, 153;   % Verde -> 2 (coexistence, non-osc)
                    255, 255, 102];  % Amarillo -> 3 (coexistence, oscill)];
color_map_pastel = color_map_pastel / 255;

figure(1);

for p1 = 1:length(x5)
    subplot(1, length(x5), p1);

    [X, Y] = meshgrid(Topt_x_0, Topt_y_0);
    contourf(X, Y, R2{p1}', 2000, 'LineStyle', 'none');
    colormap(color_map_pastel);

    ax = gca;
    ax.FontSize = 20;

    xlim([14, Topt_x_0_end]);
    ylim([14, Topt_x_0_end]);   
    axis square;
    xticks([14, 16, 18, 20]);
    yticks([14, 16, 18, 20]);

    xlabel('T_{opt,x}');  
    ylabel('T_{opt,y}');
    set(gca, 'TickLabelInterpreter', 'latex', 'Fontsize', 20);
end

toc;
% ========================================================================
% End of script
% ========================================================================

