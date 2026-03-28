% SPRING_OPTIMIZE  Find the minimum-mass helical compression spring using fmincon,
% then validate the result with a brute-force parametric sweep.
%
% Design variables (optimized in SI, displayed in SI + imperial):
%   x(1) = d   wire diameter       [m]
%   x(2) = D   mean coil diameter  [m]
%   x(3) = Na  number of active coils
%
% Run:  spring_optimize
% Requires: spring_analysis.m, spring_plot.m

clear; clc; close all;

% =========================================================================
% Problem parameters
% =========================================================================
F    = 500;     % maximum load (N)  ~112 lbf
f_op = 20;      % operating frequency (Hz) — e.g. a valve-spring application
delta_min = 10e-3;   % minimum required deflection (m) = 10 mm

% Constraint multipliers
tau_SF      = 1.0;   % stress safety factor numerator (<=1 means no extra margin beyond 0.45*Sut)
freq_ratio  = 13;    % f_n must be at least this many times f_op (surge avoidance)
C_min       = 4;     % spring index lower bound (tight-coil manufacturability)
C_max       = 12;    % spring index upper bound (loose-coil stability)
LfD_max     = 4.0;   % free-length / mean-diameter ratio (buckling limit)

% =========================================================================
% Bounds on design variables
% =========================================================================
%           d (m)         D (m)        Na
lb = [ 0.5e-3,   5e-3,    3 ];
ub = [ 5.0e-3,  50e-3,   20 ];

% =========================================================================
% Objective: minimize mass
% =========================================================================
obj = @(x) spring_mass(x, F, f_op);

% =========================================================================
% Nonlinear constraints (all written as g(x) <= 0)
% =========================================================================
nonlcon = @(x) spring_constraints(x, F, f_op, delta_min, freq_ratio, ...
                                   C_min, C_max, LfD_max);

% =========================================================================
% fmincon — interior-point algorithm, multiple starts for robustness
% =========================================================================
options = optimoptions('fmincon', ...
    'Algorithm',          'interior-point', ...
    'Display',            'off', ...
    'MaxFunctionEvaluations', 5000, ...
    'OptimalityTolerance',    1e-8, ...
    'ConstraintTolerance',    1e-6);

% Latin-hypercube-style multi-start (8 starting points)
n_starts = 8;
rng(42);
x_starts = lb + rand(n_starts, 3) .* (ub - lb);

best_mass = inf;
best_x    = [];
for i = 1:n_starts
    x0 = x_starts(i,:);
    try
        [xi, fi, flag] = fmincon(obj, x0, [], [], [], [], lb, ub, nonlcon, options);
        if flag > 0 && fi < best_mass
            [c, ~] = nonlcon(xi);
            if all(c <= 1e-6)          % feasibility check
                best_mass = fi;
                best_x    = xi;
            end
        end
    catch
    end
end

if isempty(best_x)
    error('fmincon could not find a feasible solution. Check problem parameters.');
end

d_opt  = best_x(1);
D_opt  = best_x(2);
Na_opt = best_x(3);

% =========================================================================
% Retrieve full performance metrics at optimum
% =========================================================================
[tau_max, delta, f_n, mass, k, Ls, Lf, tau_allow, C, Kw] = ...
    spring_analysis(d_opt, D_opt, Na_opt, F, f_op);

SF = tau_allow / tau_max;   % stress safety factor

% =========================================================================
% Console output — SI and Imperial
% =========================================================================
fprintf('\n');
fprintf('=================================================================\n');
fprintf('  OPTIMAL HELICAL COMPRESSION SPRING — ASTM A228 Music Wire\n');
fprintf('=================================================================\n');
fprintf('\n  ── Design Variables ──────────────────────────────────────────\n');
fprintf('  Wire diameter        d  = %7.3f mm   = %6.4f in\n',  d_opt*1e3,  d_opt/0.0254);
fprintf('  Mean coil diam.      D  = %7.3f mm   = %6.4f in\n',  D_opt*1e3,  D_opt/0.0254);
fprintf('  Active coils         Na = %7.2f\n',                  Na_opt);
fprintf('\n  ── Geometry ──────────────────────────────────────────────────\n');
fprintf('  Spring index         C  = %7.3f       (target 4–12)\n',    C);
fprintf('  Wahl factor          Kw = %7.4f\n',                        Kw);
fprintf('  Solid height         Ls = %7.3f mm   = %6.4f in\n', Ls*1e3, Ls/0.0254);
fprintf('  Free length          Lf = %7.3f mm   = %6.4f in\n', Lf*1e3, Lf/0.0254);
fprintf('  Lf/D ratio               %7.3f       (limit < 4.0)\n',   Lf/D_opt);
fprintf('\n  ── Performance ───────────────────────────────────────────────\n');
fprintf('  Spring rate          k  = %7.2f N/mm = %6.2f lbf/in\n', k/1e3, k*0.00571015);
fprintf('  Max deflection       δ  = %7.3f mm   = %6.4f in\n',  delta*1e3, delta/0.0254);
fprintf('  Max shear stress  τ_max = %7.2f MPa  = %6.2f ksi\n', tau_max/1e6, tau_max/6894.76/1e3);
fprintf('  Allowable stress  τ_all = %7.2f MPa  = %6.2f ksi\n', tau_allow/1e6, tau_allow/6894.76/1e3);
fprintf('  Stress safety factor SF = %7.3f\n',                   SF);
fprintf('  Natural frequency  f_n  = %7.2f Hz   (%.0fx operating)\n', f_n, f_n/f_op);
fprintf('\n  ── Mass ──────────────────────────────────────────────────────\n');
fprintf('  Spring mass          m  = %7.4f kg   = %6.4f lbm\n', mass, mass*2.20462);
fprintf('=================================================================\n\n');

% =========================================================================
% Parametric sweep for contour plot and Pareto curve
% =========================================================================
fprintf('Running parametric sweep (this may take ~10 s)...\n');

Nd = 40;
ND = 40;
d_vec  = linspace(0.5e-3, 5e-3,  Nd);
D_vec  = linspace(5e-3,  50e-3,  ND);

MASS   = nan(ND, Nd);
STRESS = nan(ND, Nd);
DELTA  = nan(ND, Nd);
FEASIBLE = false(ND, Nd);

% For each (d, D) pair, find the Na that minimises mass while satisfying
% all constraints, using a simple scalar fmincon.
opt1d = optimoptions('fmincon','Display','off','OptimalityTolerance',1e-8, ...
                     'ConstraintTolerance',1e-6,'MaxFunctionEvaluations',400);

for id = 1:Nd
    for iD = 1:ND
        di = d_vec(id);
        Di = D_vec(iD);
        % Quick feasibility pre-check on spring index
        Ci = Di/di;
        if Ci < C_min || Ci > C_max, continue; end

        obj1 = @(Na) sweep_mass(di, Di, Na, F, f_op);
        con1 = @(Na) sweep_con(di, Di, Na, F, f_op, delta_min, freq_ratio, LfD_max);
        try
            [Na_i, m_i, fl] = fmincon(obj1, 8, [], [], [], [], 3, 20, con1, opt1d);
            if fl > 0
                [c1,~] = con1(Na_i);
                if all(c1 <= 1e-6)
                    [tm, delt, ~, ~, ~] = spring_analysis(di, Di, Na_i, F, f_op);
                    MASS(iD, id)    = m_i;
                    STRESS(iD, id)  = tm;
                    DELTA(iD, id)   = delt;
                    FEASIBLE(iD,id) = true;
                end
            end
        catch
        end
    end
end
fprintf('Sweep complete.\n\n');

% =========================================================================
% Generate figures
% =========================================================================
spring_plot(d_vec, D_vec, MASS, STRESS, DELTA, FEASIBLE, ...
            d_opt, D_opt, Na_opt, F, f_op, delta_min, freq_ratio, ...
            C_min, C_max, LfD_max);

% =========================================================================
% Helper: objective wrapper (scalar mass)
% =========================================================================
function m = spring_mass(x, F, f_op)
    [~,~,~,m] = spring_analysis(x(1), x(2), x(3), F, f_op);
end

% =========================================================================
% Helper: nonlinear constraint vector for fmincon (g<=0 convention)
% =========================================================================
function [c, ceq] = spring_constraints(x, F, f_op, delta_min, freq_ratio, ...
                                        C_min, C_max, LfD_max)
    d  = x(1); D = x(2); Na = x(3);
    [tau_max, delta, f_n, ~, ~, Ls, Lf, tau_allow, C] = ...
        spring_analysis(d, D, Na, F, f_op);

    c(1) = tau_max - tau_allow;          % stress must not exceed allowable
    c(2) = Ls - Lf + 1e-4;              % solid height < free length (1e-4 m margin)
    c(3) = C_min - C;                   % C >= C_min  → C_min - C <= 0
    c(4) = C - C_max;                   % C <= C_max
    c(5) = delta_min - delta;           % deflection >= required
    c(6) = freq_ratio*f_op - f_n;       % f_n >= freq_ratio * f_op
    c(7) = Lf/D - LfD_max;             % buckling: Lf/D <= LfD_max

    ceq = [];
end

% =========================================================================
% Sweep helpers (scalar Na)
% =========================================================================
function m = sweep_mass(d, D, Na, F, f_op)
    [~,~,~,m] = spring_analysis(d, D, Na, F, f_op);
end

function [c, ceq] = sweep_con(d, D, Na, F, f_op, delta_min, freq_ratio, LfD_max)
    [tau_max, delta, f_n, ~, ~, Ls, Lf, tau_allow] = ...
        spring_analysis(d, D, Na, F, f_op);
    c(1) = tau_max - tau_allow;
    c(2) = Ls - Lf + 1e-4;
    c(3) = delta_min - delta;
    c(4) = freq_ratio*f_op - f_n;
    c(5) = Lf/D - 4.0;
    ceq  = [];
end
