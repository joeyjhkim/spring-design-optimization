function spring_plot(d_vec, D_vec, MASS, STRESS, DELTA, FEASIBLE, ...
                     d_opt, D_opt, Na_opt, F, f_op, delta_min, freq_ratio, ...
                     C_min, C_max, LfD_max)
% SPRING_PLOT  Generate all four diagnostic figures for the spring optimisation.
%
% Figure 1 — Mass contour (d vs D) with constraint boundaries + optimal point
% Figure 2 — Stress vs deflection Pareto-style scatter over feasible designs
% Figure 3 — Sensitivity: mass vs ±10 % tightening of each constraint
% Figure 4 — 3-D surface: spring rate vs d vs D  (Na fixed at optimum)

d_mm = d_vec * 1e3;    % convert to mm for axis labels
D_mm = D_vec * 1e3;

% =========================================================================
% Figure 1 — Mass contour + constraint boundaries
% =========================================================================
fig1 = figure('Name','Mass Contour','NumberTitle','off','Position',[50 50 750 600]);

% --- filled contour of mass (g) over the (d,D) plane
MASS_g = MASS * 1e3;   % kg → g
[D_grid, d_grid] = meshgrid(D_mm, d_mm);   % note: MASS is (iD, id)
MASS_g_T = MASS_g';   % transpose so rows=d, cols=D for surf/contourf

% Use only feasible cells; mark infeasible as NaN
MASS_plot = MASS_g_T;
MASS_plot(~FEASIBLE') = NaN;

contourf(D_mm, d_mm, MASS_plot, 20, 'LineColor','none');
hold on;
colormap(parula);
cb = colorbar;
cb.Label.String = 'Spring mass (g)';

% --- constraint boundary: spring index C = D/d
%     C_min → D = C_min * d   ;  C_max → D = C_max * d
for Cv = [C_min, C_max]
    D_line = Cv .* d_mm;
    valid  = D_line >= D_mm(1) & D_line <= D_mm(end);
    if any(valid)
        plot(D_line(valid), d_mm(valid), 'r--', 'LineWidth', 1.5);
    end
end
% label the C lines
text(D_mm(end)*0.55, D_mm(end)*0.55/C_min * 0.95, sprintf('C=%d',C_min), ...
    'Color','r','FontSize',9,'HorizontalAlignment','center');
text(D_mm(end)*0.55, D_mm(end)*0.55/C_max * 1.08, sprintf('C=%d',C_max), ...
    'Color','r','FontSize',9,'HorizontalAlignment','center');

% --- constraint boundary: stress (find d that gives tau_max = tau_allow for mid-Na)
Na_ref = Na_opt;
d_stress_boundary = nan(size(D_mm));
for iD = 1:length(D_mm)
    Di = D_mm(iD)*1e-3;
    % solve tau_max(d) = tau_allow(d) numerically
    fun = @(d) stress_ratio(d, Di, Na_ref, F) - 1;
    try
        d_sol = fzero(fun, [0.5e-3, 5e-3]);
        d_stress_boundary(iD) = d_sol*1e3;
    catch; end
end
valid = ~isnan(d_stress_boundary) & d_stress_boundary >= d_mm(1) & d_stress_boundary <= d_mm(end);
if any(valid)
    plot(D_mm(valid), d_stress_boundary(valid), 'm-', 'LineWidth', 1.5);
end

% --- optimal point
plot(D_opt*1e3, d_opt*1e3, 'kp', 'MarkerSize', 14, 'MarkerFaceColor','yellow', ...
     'LineWidth', 1.2);

legend({'Feasible region', sprintf('C = %d boundary',C_min), ...
        sprintf('C = %d boundary',C_max), 'Stress limit (τ=τ_{allow})', ...
        'Optimal point'}, 'Location','northwest','FontSize',8);
xlabel('Mean coil diameter  D  (mm)','FontSize',11);
ylabel('Wire diameter  d  (mm)','FontSize',11);
title('Spring mass (g) — feasible design space','FontSize',12);
grid on; axis tight;
saveas(fig1, 'fig1_mass_contour.png');

% =========================================================================
% Figure 2 — Stress vs deflection Pareto scatter
% =========================================================================
fig2 = figure('Name','Stress-Deflection Pareto','NumberTitle','off','Position',[100 100 700 520]);

tau_vals  = STRESS(FEASIBLE) / 1e6;   % MPa
delta_vals = DELTA(FEASIBLE) * 1e3;   % mm
mass_vals  = MASS(FEASIBLE)  * 1e3;   % g

h_sc = scatter(delta_vals, tau_vals, 30, mass_vals, 'filled', 'MarkerEdgeColor','none', ...
               'MarkerFaceAlpha', 0.7);
colormap(fig2, hot);
cb2 = colorbar;
cb2.Label.String = 'Mass (g)';

% mark optimal — hold must come after scatter so colorbar doesn't count
hold on;
[tau_opt, delta_opt] = spring_analysis_scalars(d_opt, D_opt, Na_opt, F, f_op);
h_opt = plot(delta_opt*1e3, tau_opt/1e6, 'kp', 'MarkerSize',13, ...
             'MarkerFaceColor','cyan', 'LineWidth',1.2);

xlabel('Deflection  δ  (mm)','FontSize',11);
ylabel('Max shear stress  τ_{max}  (MPa)','FontSize',11);
title('Feasible design space — Stress vs Deflection (coloured by mass)','FontSize',11);
% Pass handles explicitly so the colorbar child doesn't skew the count
legend([h_sc, h_opt], {'Feasible designs','Optimal point'}, ...
       'Location','best','FontSize',9);
grid on;
saveas(fig2, 'fig2_pareto_stress_deflection.png');

% =========================================================================
% Figure 3 — Sensitivity analysis
% =========================================================================
fig3 = figure('Name','Sensitivity','NumberTitle','off','Position',[150 150 800 520]);

constraint_names = {'\tau_{allow}', 'C_{min}', 'C_{max}', '\delta_{min}', ...
                    'f_n ratio', 'L_f/D limit'};
base_vals  = [0.45,  C_min,  C_max,  delta_min*1e3,  freq_ratio, LfD_max];
perturbations = [-0.1, -0.05, 0, 0.05, 0.10];  % fraction

n_con = length(constraint_names);
sens_mass = nan(n_con, length(perturbations));

opt_opts = optimoptions('fmincon','Display','off','OptimalityTolerance',1e-8, ...
                        'ConstraintTolerance',1e-6,'MaxFunctionEvaluations',2000);
lb_s = [0.5e-3, 5e-3, 3];
ub_s = [5e-3, 50e-3, 20];

for ic = 1:n_con
    for ip = 1:length(perturbations)
        pv = base_vals;
        pv(ic) = base_vals(ic) * (1 + perturbations(ip));

        % rebuild constraint with perturbed value
        tau_factor = pv(1);     % fraction of Sut used as allowable
        Cmin_p = pv(2);  Cmax_p = pv(3);
        dmin_p = pv(4)*1e-3;
        fr_p   = pv(5);
        LfD_p  = pv(6);

        nonlcon_p = @(x) con_perturbed(x, F, f_op, tau_factor, dmin_p, fr_p, ...
                                        Cmin_p, Cmax_p, LfD_p);
        obj_s = @(x) mass_obj(x, F, f_op);
        try
            [xs, fs, fl] = fmincon(obj_s, [d_opt, D_opt, Na_opt], [], [], [], [], ...
                                   lb_s, ub_s, nonlcon_p, opt_opts);
            if fl > 0
                [c_chk, ~] = nonlcon_p(xs);
                if all(c_chk <= 1e-5)
                    sens_mass(ic, ip) = fs * 1e3;   % g
                end
            end
        catch; end
    end
end

% Normalise relative to 0 % perturbation (ip=3)
base_mass_g = sens_mass(:, 3);
sens_rel = (sens_mass - base_mass_g) ./ base_mass_g * 100;

colors = lines(n_con);
hold on;
for ic = 1:n_con
    plot(perturbations*100, sens_rel(ic,:), '-o', 'Color', colors(ic,:), ...
         'LineWidth', 1.8, 'MarkerSize', 6, 'MarkerFaceColor', colors(ic,:));
end
xline(0, 'k--', 'LineWidth', 0.8);
yline(0, 'k--', 'LineWidth', 0.8);

xlabel('Constraint tightening (%)','FontSize',11);
ylabel('\Delta mass from baseline (%)','FontSize',11);
title('Sensitivity: mass change vs constraint tightening ±10 %','FontSize',11);
legend(constraint_names, 'Location','best','FontSize',9);
grid on;
saveas(fig3, 'fig3_sensitivity.png');

% =========================================================================
% Figure 4 — 3-D surface: spring rate vs d vs D  (Na = Na_opt)
% =========================================================================
fig4 = figure('Name','Spring Rate Surface','NumberTitle','off','Position',[200 200 800 580]);

G4 = 81.7e9;
% meshgrid(X,Y) → X varies along columns, Y along rows
% surf(X,Y,Z)   → X is 1×Ncols, Y is 1×Nrows, Z is Nrows×Ncols
% So: X = D_mm (columns), Y = d_mm (rows) → Z must be (Nd × ND)
[D_g, d_g] = meshgrid(D_mm*1e-3, d_mm*1e-3);   % D_g,d_g are (Nd × ND)
K_surf = (G4 .* d_g.^4) ./ (8 .* D_g.^3 .* Na_opt);   % (Nd × ND) N/m
K_surf_Nmm = K_surf / 1e3;                              % N/mm

% surf(X-vec, Y-vec, Z): X-vec length = cols of Z = ND, Y-vec length = rows of Z = Nd
surf(D_mm, d_mm, K_surf_Nmm, 'EdgeColor','none', 'FaceAlpha', 0.85);
colormap(fig4, turbo);
cb4 = colorbar;
cb4.Label.String = 'Spring rate  k  (N/mm)';
shading interp;

% mark optimal point on the surface
hold on;
k_opt = (G4 * d_opt^4) / (8 * D_opt^3 * Na_opt) / 1e3;
plot3(D_opt*1e3, d_opt*1e3, k_opt, 'kp', 'MarkerSize',13, ...
      'MarkerFaceColor','white', 'LineWidth',1.2);

xlabel('Mean coil diameter  D  (mm)','FontSize',11);
ylabel('Wire diameter  d  (mm)','FontSize',11);
zlabel('Spring rate  k  (N/mm)','FontSize',11);
title(sprintf('Spring rate surface  (N_a = %.1f)', Na_opt),'FontSize',12);
legend({'k surface','Optimal point'},'Location','best','FontSize',9);
view([-35, 28]);
saveas(fig4, 'fig4_spring_rate_surface.png');

fprintf('Figures saved: fig1_mass_contour.png, fig2_pareto_stress_deflection.png,\n');
fprintf('               fig3_sensitivity.png,   fig4_spring_rate_surface.png\n\n');

% =========================================================================
% Local helpers
% =========================================================================
function r = stress_ratio(d, D, Na, F)
    [tau, ~,~,~,~,~,~, tau_all] = spring_analysis(d, D, Na, F, 1);
    r = tau / tau_all;
end

function [tau, delta] = spring_analysis_scalars(d, D, Na, F, f_op)
    [tau, delta] = spring_analysis(d, D, Na, F, f_op);
end

function m = mass_obj(x, F, f_op)
    [~,~,~,m] = spring_analysis(x(1), x(2), x(3), F, f_op);
end

function [c, ceq] = con_perturbed(x, F, f_op, tau_frac, dmin, fr, Cmin, Cmax, LfD)
    d = x(1); D = x(2); Na = x(3);
    G   = 81.7e9;
    rho = 7850;
    d_mm_w = d*1e3;
    Sut    = (2211/d_mm_w^0.145)*1e6;
    tau_allow = tau_frac * Sut;
    C  = D/d;
    Kw = (4*C-1)/(4*C-4) + 0.615/C;
    tau_max = Kw*(8*F*D)/(pi*d^3);
    delta   = (8*F*D^3*Na)/(G*d^4);
    f_n     = (d/(pi*D^2*Na))*sqrt(G/(2*rho));
    Ls      = (Na+2)*d;
    Lf      = delta + Ls + 0.1*delta;

    c(1) = tau_max - tau_allow;
    c(2) = Ls - Lf + 1e-4;
    c(3) = Cmin - C;
    c(4) = C - Cmax;
    c(5) = dmin - delta;
    c(6) = fr*f_op - f_n;
    c(7) = Lf/D - LfD;
    ceq  = [];
end

end
