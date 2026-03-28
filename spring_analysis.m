function [tau_max, delta, f_n, mass, k, Ls, Lf, tau_allow, C, Kw] = spring_analysis(d, D, Na, F, f_op)
% SPRING_ANALYSIS  Compute performance metrics for a helical compression spring.
%
% Inputs (SI units):
%   d     - wire diameter (m)
%   D     - mean coil diameter (m)
%   Na    - number of active coils (dimensionless)
%   F     - maximum applied load (N)
%   f_op  - operating frequency (Hz), used for surge check
%
% Outputs:
%   tau_max   - maximum shear stress with Wahl correction (Pa)
%   delta     - deflection under load F (m)
%   f_n       - natural frequency / surge frequency (Hz)
%   mass      - spring mass (kg)
%   k         - spring rate (N/m)
%   Ls        - solid height (m)
%   Lf        - free length (m)
%   tau_allow - allowable shear stress 0.45*Sut (Pa)
%   C         - spring index D/d
%   Kw        - Wahl stress correction factor

% -------------------------------------------------------------------------
% Material: ASTM A228 music wire
% -------------------------------------------------------------------------
G   = 81.7e9;       % shear modulus (Pa)
rho = 7850;         % density (kg/m^3)

% Sut empirical curve (AP approximation), d converted to mm for the formula
d_mm  = d * 1e3;
Sut   = (2211 / (d_mm^0.145)) * 1e6;   % ultimate tensile strength (Pa)
tau_allow = 0.45 * Sut;                 % allowable shear stress (Zimmerli criterion)

% -------------------------------------------------------------------------
% Spring index
% C = D/d
% Physical meaning: governs curvature of the wire. Low C → tight coil →
% high stress concentration; high C → loose coil → prone to buckling/tangle.
% -------------------------------------------------------------------------
C  = D / d;

% -------------------------------------------------------------------------
% Wahl stress correction factor
% Accounts for wire curvature (inner surface sees higher stress) and
% direct shear.  More accurate than the simpler AM factor for static loads.
% -------------------------------------------------------------------------
Kw = (4*C - 1)/(4*C - 4) + 0.615/C;

% -------------------------------------------------------------------------
% Maximum shear stress (Pa)
% Standard torsion formula augmented by Kw.
% -------------------------------------------------------------------------
tau_max = Kw * (8 * F * D) / (pi * d^3);

% -------------------------------------------------------------------------
% Spring rate (N/m)
% From Castigliano's theorem applied to a helical spring.
% -------------------------------------------------------------------------
k = (G * d^4) / (8 * D^3 * Na);

% -------------------------------------------------------------------------
% Deflection under load F (m)
% δ = F/k  (equivalently the closed-form expression below)
% -------------------------------------------------------------------------
delta = (8 * F * D^3 * Na) / (G * d^4);

% -------------------------------------------------------------------------
% Natural (surge) frequency (Hz)
% First longitudinal resonance of the spring treated as a distributed-mass
% rod.  Designer must keep f_n well above operating frequency to avoid
% resonant coil clash (surge).
% -------------------------------------------------------------------------
f_n = (d / (pi * D^2 * Na)) * sqrt(G / (2 * rho));

% -------------------------------------------------------------------------
% Solid height — closed & ground ends add 2 inactive coils
% Ls = (Na + 2) * d
% -------------------------------------------------------------------------
Ls = (Na + 2) * d;

% -------------------------------------------------------------------------
% Free length
% Must accommodate full deflection, solid height, and 10 % clash clearance.
% -------------------------------------------------------------------------
clearance = 0.1 * delta;        % 10 % of max deflection as coil clash clearance
Lf = delta + Ls + clearance;

% -------------------------------------------------------------------------
% Mass  (wire length × cross-section area × density)
% Wire length ≈ π·D·(Na+2) for closed-ground ends
% -------------------------------------------------------------------------
L_wire = pi * D * (Na + 2);
mass   = rho * (pi/4 * d^2) * L_wire;

end
