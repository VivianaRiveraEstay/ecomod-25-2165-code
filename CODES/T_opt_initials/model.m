function dY = model(~, Y, P)
% MODEL  Right-hand side of a prey–predator eco-evolutionary model under warming.
%
% State vector Y (5x1):
%   Y(1) = Prey density
%   Y(2) = Prey trait (dimensionless, 0–1)            -> affects prey thermal optimum
%   Y(3) = Predator density
%   Y(4) = Predator trait (dimensionless, 0–1)        -> affects predator thermal optimum
%   Y(5) = Habitat temperature (T_h)
%
% Parameter vector P:
%   P = [ bmax, theta, m0, alpha, gamma, c, Topt_x_0, mu, epsilon, Gx, ...
%         amax, phi, h_opt, p, q0, delta, beta, sigma, Topt_y_0, eta, Gy ]
%
% Meaning (grouped):
%   Prey:
%     bmax        max birth rate
%     theta       breadth (sd) of prey birth-rate thermal curve
%     m0          baseline mortality at reference temperature
%     alpha       temperature sensitivity of mortality
%     gamma       warming adaptation on mortality (prey)
%     c           intraspecific competition coefficient
%     Topt_x_0    baseline prey thermal optimum
%     mu          plasticity scaling for prey trait in Topt
%     Gx          evolutionary speed (prey)
%
%   Predator:
%     amax        max attack rate
%     phi         curvature in handling-time function
%     h_opt       baseline handling time
%     p           conversion efficiency
%     q0          baseline predator mortality at reference temperature
%     delta       warming adaptation on mortality (predator)
%     beta        temperature sensitivity of predator mortality
%     sigma       breadth (sd) of predator attack-rate thermal curve
%     Topt_y_0    baseline predator thermal optimum
%     eta         plasticity scaling for predator trait in Topt
%     Gy          evolutionary speed (predator)
%
%   Warming:
%     epsilon     rate of warming for T_h (piecewise, see below)
%
% Notes:
% - Functional response is Holling type II with temperature/trait-dependent
%   attack rate a(T) and handling time h(T).
% - Trait dynamics are turned on only after temperature exceeds a threshold
%   relative to each species’ baseline optimum plus a linear function of the trait
%   (see “Adaptation switches” below). This reproduces the original logic.

% -----------------------------
% Unpack parameters
% -----------------------------
bmax      = P(1);
theta     = P(2);
m0        = P(3);
alpha     = P(4);
gamma     = P(5);
c         = P(6);
Topt_x_0  = P(7);
mu        = P(8);
epsilon   = P(9);
Gx        = P(10);

amax      = P(11);
phi       = P(12);
h_opt     = P(13);
p         = P(14);
q0        = P(15);
delta     = P(16);
beta      = P(17);
sigma     = P(18);
Topt_y_0  = P(19);
eta       = P(20);
Gy        = P(21);

% -----------------------------
% Temperature/trait-dependent rates (prey)
% -----------------------------
% Prey birth rate:
%   b(T) = bmax * exp( - (T_h - (mu * u_x + Topt_x_0))^2 / (2*theta^2) )
b   = bmax * exp( (-(Y(5) - (mu*Y(2) + Topt_x_0))^2) / (2*theta^2) );

% Sensitivity wrt prey trait u_x
b_u = b * mu * (Y(5) - (mu*Y(2) + Topt_x_0)) / theta^2;

% Prey mortality:
%   m(T,u_x) = (m0 - gamma * u_x) * exp(alpha * T_h)
m   = (m0 - gamma * Y(2)) * exp(alpha * Y(5));
m_u = -gamma * exp(alpha * Y(5));

% -----------------------------
% Temperature/trait-dependent rates (predator)
% -----------------------------
% Predator attack rate:
%   a(T) = amax * exp( - (T_h - (eta * u_y + Topt_y_0))^2 / (2*sigma^2) )
a   = amax * exp( (-(Y(5) - (eta*Y(4) + Topt_y_0))^2) / (2*sigma^2) );

% Handling time:
%   h(T) = phi * (T_h - (eta*u_y + Topt_y_0))^2 + h_opt
h   = phi * (Y(5) - (eta*Y(4) + Topt_y_0))^2 + h_opt;

% Predator mortality:
%   q(T,u_y) = (q0 - delta * u_y) * exp(beta * T_h)
q   = (q0 - delta * Y(4)) * exp(beta * Y(5));

% Type II functional response and trait sensitivities
F   = Y(1) * a / (1 + a*h*Y(1));

% Sensitivities wrt predator trait u_y
a_v = amax * exp( (-(Y(5) - (eta*Y(4) + Topt_y_0))^2) / (2*sigma^2) ) ...
            * eta * (Y(5) - (eta*Y(4) + Topt_y_0)) / sigma;     % as in original code
h_v = -2 * phi * (Y(5) - (eta*Y(4) + Topt_y_0)) * eta;
q_v = -delta * exp(beta * Y(5));

% Sensitivity of F wrt u_y (product/quotient rule as in the original)
F_v = ( a_v*Y(1)*(1 + a*h*Y(1)) ...
      - (a_v*h*Y(1) + a*h_v*Y(1)) * a*Y(1) ) ...
      / (1 + a*h*Y(1))^2;

% -----------------------------
% ODE system
% -----------------------------
dY = zeros(5,1);

% Prey density: logistic growth + temperature-dependent birth/mortality − predation
dY(1) = Y(1) * (b - m) - c * Y(1)^2 - Y(3) * F;

% Prey trait (evolutionary change)
dY(2) = (1 - Y(2)) * Gx * (b_u - m_u);

% Predator density: growth via consumption − mortality
dY(3) = p * Y(3) * F - Y(3) * q;

% Predator trait (evolutionary change)
dY(4) = (1 - Y(4)) * Gy * (p * F_v - q_v);

% Temperature dynamics (baseline warming rate)
dY(5) = epsilon;

% -----------------------------
% Warming schedule (piecewise, same logic as original):
% Keep warming while T_h < epsilon*200 + 18, otherwise stop (dT/dt = 0)
% -----------------------------
if Y(5) < epsilon * 200 + 18
    dY(5) = epsilon;
else
    dY(5) = 0;
end

% -----------------------------
% Adaptation switches (same conditions as original):
%   - Prey trait evolves only if T_h > Topt_x_0 + 3*u_x, else dY(2) = 0
%   - Predator trait evolves only if T_h > Topt_y_0 + 3*u_y, else dY(4) = 0
% -----------------------------
if Y(5) <= Topt_x_0 + Y(2) * 3
    dY(2) = 0;
else
    dY(2) = (1 - Y(2)) * Gx * (b_u - m_u);
end

if Y(5) <= Topt_y_0 + Y(4) * 3
    dY(4) = 0;
else
    dY(4) = (1 - Y(4)) * Gy * (p * F_v - q_v);
end

end

