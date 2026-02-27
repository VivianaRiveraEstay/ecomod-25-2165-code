%======================================================================
% Grid scan over initial thermal optima (Topt_x0, Topt_y0)
% Predator–prey eco-evolutionary model across N patches under warming
%
% For each pair (Topt_x0, Topt_y0) on a regular grid, this script:
%   1) Builds parameter vectors (homogeneous across patches).
%   2) Integrates the ODE system with ode45 (model_rhs.m).
%   3) Enforces non-negativity and a small extinction threshold.
%   4) Classifies per-patch outcomes (R1 ∈ {0,1,2,3}):
%        0 = extinction (both), 1 = prey-only, 2 = coexistence (non-osc),
%        3 = coexistence (oscillatory)
%   5) Stores mean densities per patch near the end of simulation.
%
% Outputs (cells of size m1 x m2, where m1=|Topt_x grid|, m2=|Topt_y grid|):
%   - R{g1,g2}   : 1xN integer vector of classes per patch
%   - D_x{g1,g2} : 1xN mean predator density (note: name kept for compatibility)
%   - D_y{g1,g2} : 1xN mean prey density     (note: name kept for compatibility)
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
amp_threshold  = 1;       % amplitude threshold to detect oscillations

% (Optional) dispersal adjacency — kept for compatibility if used in model_rhs
Ax = zeros(N);
Ay = zeros(N);
for k = 1:N
    Ax(k,k+1) = 0.1;  Ax(k+1,k) = 0.1;
    Ay(k,k+1) = 0.1;  Ay(k+1,k) = 0.1;
end

% -----------------------
% Parameters (per patch) — constants across the grid
% -----------------------
bmax   = 0.5  * ones(1,N);  % prey max birth rate
theta  = 5    * ones(1,N);  % breadth of birth-rate function
m0     = 0.1  * ones(1,N);  % prey mortality at ref. temperature
alpha  = 0.01 * ones(1,N);  % temp. sensitivity (prey mortality)
gamma  = 0.0001*ones(1,N);  % warming adjustment on prey mortality (tiny)
c      = 0.01 * ones(1,N);  % intraspecific competition

mu     = 3    * ones(1,N);  % prey trait plasticity
epsilon= 0.03 * ones(1,N);  % warming rate (e.g., 0.02–0.04)
Gx     = 0.0  * ones(1,N);  % prey evolutionary speed (no adaptation when Gx=0)

amax   = 0.5  * ones(1,N);  % predator max attack rate
phi    = 0.01 * ones(1,N);  % temp. sensitivity (predator mortality)
h_opt  = 0.5  * ones(1,N);  % handling time
p      = 0.1  * ones(1,N);  % conversion coefficient
q0     = 0.01 * ones(1,N);  % predator mortality at ref. temperature
delta  = 0.0001*ones(1,N);  % warming adjustment on predator mortality (tiny)
beta   = 0.01 * ones(1,N);  % temp. sensitivity (predator mortality)
sigma  = 3    * ones(1,N);  % breadth of attack-rate function

eta    = 3    * ones(1,N);  % predator trait plasticity
Gy     = 0.0  * ones(1,N);  % predator evolutionary speed (no adaptation when Gx=0)

% -----------------------
% Grids for initial thermal optima (homogeneous across patches)
% -----------------------
Topt_min = 12; Topt_max = 26; step = 2;
Topt_x_00 = Topt_min:step:Topt_max;   % grid for prey Topt initial value
Topt_y_00 = Topt_min:step:Topt_max;   % grid for predator Topt initial value

m1 = numel(Topt_x_00);
m2 = numel(Topt_y_00);

% Pre-allocate homogeneous vectors per grid point
Topt_x_000 = zeros(m1, N);
Topt_y_000 = zeros(m2, N);
for l = 1:m1, Topt_x_000(l,:) = repmat(Topt_x_00(l), 1, N); end
for l = 1:m2, Topt_y_000(l,:) = repmat(Topt_y_00(l), 1, N); end

% -----------------------
% Outputs (cells over the grid)
% -----------------------
R  = cell(m1, m2);   % classes per patch
D_x= cell(m1, m2);   % mean predator density per patch (name kept)
D_y= cell(m1, m2);   % mean prey density per patch    (name kept)

% -----------------------
% Integration settings
% -----------------------
t_custom = linspace(0, 5000, 1000);
options  = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

% -----------------------
% Initial conditions (common for all grid points)
% -----------------------
prey0      = 20*ones(1,N);
preyTrait0 = 0*ones(1,N);
pred0      = 10*ones(1,N);
predTrait0 = 0*ones(1,N);
Tmean0     = 12:(12+N-1);       % initial mean habitat temperature per patch

x0 = [];
for l = 1:N
    x0 = [x0, prey0(l), preyTrait0(l), pred0(l), predTrait0(l), Tmean0(l)]; %#ok<AGROW>
end

% ======================================================================
% Main grid loop
% ======================================================================
for g1 = 1:m1
for g2 = 1:m2

    % Homogeneous initial optima across patches for this grid point
    Topt_x_0 = Topt_x_000(g1,:);   % prey
    Topt_y_0 = Topt_y_000(g2,:);   % predator

    % Pack parameters (order expected by model_rhs)
    P = [bmax theta m0 alpha gamma c Topt_x_0 mu epsilon Gx ...
         amax phi h_opt p q0 delta beta sigma Topt_y_0 eta Gy];

    % ---- Integrate
    [tv, Yv] = ode45(@(t,Y) model_rhs(t, Y, P), t_custom, x0, options);

    % ---- Enforce non-negativity and extinction threshold
    Yv(Yv < 0)             = 0;
    Yv(Yv < threshold_min) = 0;

    % ---- Per-patch classification (R1) and late-window means
    R1 = zeros(1,N);
    x_mean = zeros(1,N);  % prey mean density near the end
    y_mean = zeros(1,N);  % predator mean density near the end

    if numel(Yv) >= 501
        % Window selection for statistics
        Y_end300 = Yv(end-299:end,:);   % ~last 300 time points
        Y_end200 = Yv(end-199:end,:);   % ~last 200 time points
        Y_end100 = Yv(end-100:end,:);   % ~last 100 time points

        for l1 = 1:N
            % Recent statistics for prey (index 5*l1-4) and predator (5*l1-2)
            px = Y_end100(:, 5*l1 - 4);  % prey densities
            py = Y_end100(:, 5*l1 - 2);  % predator densities

            mpx = mean(px);  mpy = mean(py);
            maxx= max(px);   maxy= max(py);
            minx= min(px);   miny= min(py);

            % Metrics: distance to mean, amplitude, distance to last peak
            dx1 = abs(mpx - Yv(end, 5*l1 - 4));
            dy1 = abs(mpy - Yv(end, 5*l1 - 2));

            dx2 = abs(maxx - minx);
            dy2 = abs(maxy - miny);

            dx3 = abs(maxx - Yv(end, 5*l1 - 4));
            dy3 = abs(maxy - Yv(end, 5*l1 - 2));

            % Classify
            if (dx1>threshold_min && dx2>amp_threshold) || ...
               (dy1>threshold_min && dy2>amp_threshold) || ...
               (dx1>threshold_min && dx3>0.1) || ...
               (dy1>threshold_min && dy3>0.1)
                R1(l1) = 3;   % coexistence with oscillations
            elseif ((dx1<threshold_min && dy1<threshold_min) || ...
                    (dx2<amp_threshold && dy2<amp_threshold)) && ...
                    Yv(end,5*l1-4) > threshold_min && Yv(end,5*l1-2) > threshold_min
                R1(l1) = 2;   % coexistence, non-oscillatory
            elseif ((dx1<threshold_min && dy1<threshold_min) || ...
                    (dx2<amp_threshold && dy2<amp_threshold)) && ...
                    Yv(end,5*l1-4) > threshold_min && Yv(end,5*l1-2) < threshold_min
                R1(l1) = 1;   % prey-only persistence
            elseif ((dx1<threshold_min && dy1<threshold_min) || ...
                    (dx2<amp_threshold && dy2<amp_threshold)) && ...
                   (Yv(end,5*l1-4) < threshold_min && Yv(end,5*l1-2) < threshold_min)
                R1(l1) = 0;   % extinction (both)
            end

            % Means near the end:
            if R1(l1) == 3
                % For oscillatory coexistence, average over a longer window
                x_mean(l1) = mean(Y_end300(:, 5*l1 - 4));  % prey
                y_mean(l1) = mean(Y_end300(:, 5*l1 - 2));  % predator
            else
                % Otherwise, a shorter terminal window is enough
                x_mean(l1) = mean(Y_end200(:, 5*l1 - 4));  % prey
                y_mean(l1) = mean(Y_end200(:, 5*l1 - 2));  % predator
            end
        end
    else
        % Not enough points to classify robustly — fill with NaN
        R1(:)     = NaN;
        x_mean(:) = NaN;
        y_mean(:) = NaN;
    end

    % ---- Store in cells (names kept for backward-compatibility)
    D_y{g1,g2} = x_mean;   % NOTE: prey mean density
    D_x{g1,g2} = y_mean;   % NOTE: predator mean density
    R{g1,g2}   = R1;

    % Clear large arrays before next grid point
    clear tv Yv R1 x_mean y_mean;
end
end

toc;

% Example: save results
% save('scan_Topt_results.mat','R','D_x','D_y','Topt_x_00','Topt_y_00','-v7.3');
