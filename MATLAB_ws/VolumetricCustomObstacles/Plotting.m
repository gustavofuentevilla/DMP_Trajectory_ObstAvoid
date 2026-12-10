%% Plotting

% Colors
TrajectoryErg_color  = "black";
TrajectoryInit_color = hex2rgb("#d94801");
TrajectoryOpt_color  = hex2rgb("#0072b2");
Obstacules_color     = hex2rgb("#810f7c");

% Reshape potential fields back to 2D grid matrices
U_grid        = reshape(U, length(x_2), length(x_1));
U_smooth_grid = reshape(U_smooth, length(x_2), length(x_1));

% Select active obstacle representation for the union distance field:
% uses OptRes.Obs_convex (convex decomposition or raw Obs depending on
% optimizeDMPWeights options), falling back to Obs if OptRes is absent.
if exist("OptRes", "var") && isfield(OptRes, "Obs_convex") && ~isempty(OptRes.Obs_convex)
    Obs_dist = OptRes.Obs_convex;
    if isfield(OptRes, "convex_parent_idx") && ~isempty(OptRes.convex_parent_idx)
        is_decomposed = numel(OptRes.convex_parent_idx) > ...
                        numel(unique(OptRes.convex_parent_idx));
    else
        is_decomposed = numel(Obs_dist) > numel(Obs);
    end
else
    Obs_dist = Obs;
    is_decomposed = false;
end

% Compute union Euclidean distance min_m d_m(x) over the active obstacle set
num_dist_obs = numel(Obs_dist);
if num_dist_obs > 0
    D_pieces = zeros(size(Omega, 1), num_dist_obs);
    for m = 1:num_dist_obs
        poly_m = Obs_dist{m};
        in_m = inpolygon(Omega(:, 1), Omega(:, 2), poly_m(:, 1), poly_m(:, 2));
        D_pieces(:, m) = pointToPolygonDist(Omega, poly_m, in_m);
    end
    D_min = min(D_pieces, [], 2);
else
    D_min = zeros(size(Omega, 1), 1);
end
D_min_grid = reshape(D_min, length(x_2), length(x_1));

% Detect collision or out-of-domain points on optimal trajectory
in_collision_opt = false(size(X_opt, 1), 1);
for i = 1:numel(Obs)
    in_collision_opt = in_collision_opt | ...
        inpolygon(X_opt(:, 1), X_opt(:, 2), Obs{i}(:, 1), Obs{i}(:, 2));
end
out_domain_opt = (X_opt(:, 1) < L_1_l - 1e-5) | (X_opt(:, 1) > L_1_u + 1e-5) | ...
                 (X_opt(:, 2) < L_2_l - 1e-5) | (X_opt(:, 2) > L_2_u + 1e-5);

% Align ergodic reference to t_dmp for tracking error comparison
if size(X_Erg, 1) == length(t_dmp)
    X_Erg_ref = X_Erg;
else
    X_Erg_ref = interp1(Time - Time(1), X_Erg, t_dmp, "pchip");
end
err_init = vecnorm(X_init - X_Erg_ref, 2, 2);
err_opt  = vecnorm(X_opt  - X_Erg_ref, 2, 2);

% Evaluate nominal static repulsive + rotational field on Omega (w_vel = 1)
s_vis = ones(1, numel(Obs)); % +1 CCW, -1 CW per obstacle
f_rot_grid = zeros(size(Omega));

for i = 1:numel(Obs)
    pot_i = struct('A', pot_par.A(i), 'r', pot_par.r(i));
    grad_i = getPotentialGradient(Omega, Obs(i), pot_i, ...
                                  "decay", decay_type, "p", decay_p);
    f_norm = -grad_i;                          % g_i * n_i (outward)
    f_tang = [-f_norm(:, 2), f_norm(:, 1)];    % g_i * t_i (90 deg CCW)
    f_rot_grid = f_rot_grid + f_norm + gamma_t * s_vis(i) * f_tang;
end

Fx_grid = reshape(f_rot_grid(:, 1), length(x_2), length(x_1));
Fy_grid = reshape(f_rot_grid(:, 2), length(x_2), length(x_1));

%% Figure 1: Potential fields and union Euclidean distance field

fig1h = figure(1);
layout1h = tiledlayout(fig1h, 2, 3);

% --- Tile 1: Discontinuous potential (3D) ---
nexttile(layout1h, 1)
surf(x_1_grid, x_2_grid, U_grid, ...
     "FaceColor", "interp", "EdgeAlpha", 0.2);
colorbar;
title("Discontinuous Potential Field")
xtickformat('%.1f')
ytickformat('%.1f')
xlabel("$x_1$")
ylabel("$x_2$")
zlabel("$U(x)$")
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
colormap(parula(15));

% --- Tile 2: Smoothed potential (3D) ---
nexttile(layout1h, 2)
surf(x_1_grid, x_2_grid, U_smooth_grid, ...
     "FaceColor", "interp", "EdgeAlpha", 0.2);
colorbar;
hold on
for i = 1:numel(Obs)
    poly = Obs{i};
    plot3([poly(:, 1); poly(1, 1)], [poly(:, 2); poly(1, 2)], ...
          repmat(pot_par.A(i), size(poly, 1) + 1, 1), ...
          'r-', 'LineWidth', 2);
end
hold off
title("Smoothed Potential Field")
xtickformat('%.1f')
ytickformat('%.1f')
xlabel("$x_1$")
ylabel("$x_2$")
zlabel("$U_s(x)$")
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
colormap(parula(15));

% --- Tile 3: Union Euclidean distance to active obstacles (3D) ---
nexttile(layout1h, 3)
surf(x_1_grid, x_2_grid, D_min_grid, ...
     "FaceColor", "interp", "EdgeAlpha", 0.2);
colorbar;
hold on
% Small vertical offset avoids z-fighting against the flat z = 0 floor
z_eps = max(1e-4, 2e-3 * max(D_min_grid, [], "all"));
if is_decomposed
    for m = 1:numel(Obs_dist)
        poly_m = [Obs_dist{m}; Obs_dist{m}(1, :)];
        plot3(poly_m(:, 1), poly_m(:, 2), ...
              repmat(z_eps, size(poly_m, 1), 1), ...
              'w--', 'LineWidth', 1.4);
    end
end
for i = 1:numel(Obs)
    poly_c = [Obs{i}; Obs{i}(1, :)];
    plot3(poly_c(:, 1), poly_c(:, 2), ...
          repmat(1.5 * z_eps, size(poly_c, 1), 1), ...
          'r-', 'LineWidth', 2);
end
hold off
if is_decomposed
    title("Distance Union (Convex Pieces)")
    zlabel("$\min_m d_m(x)$")
else
    title("Distance to Obstacle Union")
    zlabel("$\min_i d_i(x)$")
end
xtickformat('%.1f')
ytickformat('%.1f')
xlabel("$x_1$")
ylabel("$x_2$")
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
colormap(parula(15));

% --- Tile 4: Discontinuous potential (2D) ---
nexttile(layout1h, 4)
U_raw_plot = pcolor(x_1_grid, x_2_grid, U_grid, ...
                    "EdgeColor", "none", "FaceColor", "interp");
hold on
for i = 1:numel(Obs)
    Obs_raw_plot = patch(Obs{i}(:, 1), Obs{i}(:, 2), Obstacules_color);
end
hold off
xlabel("$x_1$")
ylabel("$x_2$")
xtickformat('%.1f')
ytickformat('%.1f')
axis equal tight
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
legend([U_raw_plot, Obs_raw_plot], ["$U(x)$", "Obstacles"], ...
       "Location", "southoutside")
colormap(parula(15));

% --- Tile 5: Smoothed potential + static repulsive/rotational field (2D) ---
nexttile(layout1h, 5)
U_plot = pcolor(x_1_grid, x_2_grid, U_smooth_grid, ...
                "EdgeColor", "none", "FaceColor", "interp");
hold on
for i = 1:numel(Obs)
    Obs_plot = patch(Obs{i}(:, 1), Obs{i}(:, 2), Obstacules_color);
end
step_g = 2;
idx1 = 1:step_g:length(x_1);
idx2 = 1:step_g:length(x_2);
grad_plot = quiver(x_1(idx1), x_2(idx2), ...
                   Fx_grid(idx2, idx1), Fy_grid(idx2, idx1), ...
                   2, "black", "LineWidth", 1.5);
hold off
xlabel("$x_1$")
ylabel("$x_2$")
xtickformat('%.1f')
ytickformat('%.1f')
axis equal tight
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
legend([U_plot, Obs_plot, grad_plot], ...
       {"$U_s(x)$", "Obstacles",...
        "$\mathbf{f}_{\mathrm{obs}}(y,\dot{y})$"}, ...
        "Location", "southoutside")
colormap(parula(15));

% --- Tile 6: Union distance (2D top view with active convex partition) ---
nexttile(layout1h, 6)
D_plot = pcolor(x_1_grid, x_2_grid, D_min_grid, ...
                "EdgeColor", "none", "FaceColor", "interp");
hold on
Obs_d_plot = gobjects(0);
for m = 1:numel(Obs_dist)
    if is_decomposed
        Obs_d_plot = patch(Obs_dist{m}(:, 1), Obs_dist{m}(:, 2), ...
                           Obstacules_color, ...
                           "EdgeColor", "w", "LineStyle", "--", ...
                           "LineWidth", 1.2);
    else
        Obs_d_plot = patch(Obs_dist{m}(:, 1), Obs_dist{m}(:, 2), ...
                           Obstacules_color, ...
                           "EdgeColor", "k", "LineWidth", 1.0);
    end
end
if is_decomposed
    for i = 1:numel(Obs)
        poly_c = [Obs{i}; Obs{i}(1, :)];
        plot(poly_c(:, 1), poly_c(:, 2), "k-", "LineWidth", 1.5);
    end
end
hold off
xlabel("$x_1$")
ylabel("$x_2$")
xtickformat('%.1f')
ytickformat('%.1f')
axis equal tight
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
if ~isempty(Obs_d_plot)
    if is_decomposed
        legend([D_plot, Obs_d_plot], ...
               ["$\min_m d_m(x)$", "Convex pieces"], ...
               "Location", "southoutside")
    else
        legend([D_plot, Obs_d_plot], ...
               ["$\min_i d_i(x)$", "Obstacles"], ...
               "Location", "southoutside")
    end
else
    legend(D_plot, "$\min_i d_i(x)$", "Location", "southoutside")
end
colormap(parula(15));

set(findall(fig1h, '-property', 'Interpreter'), 'Interpreter', 'latex')
set(findall(fig1h, '-property', 'TickLabelInterpreter'), ...
    'TickLabelInterpreter', 'latex')
set(findall(fig1h, "-property", "FontSize"), "FontSize", 18)

%% Figure 2: Comparison of Ergodic (Y_d), Initial (Y_init), and Optimal (Y_opt)

fig2h = figure(2);
layout2h = tiledlayout(fig2h, 3, 6);

% --- Position vs time (Initial vs Optimal) ---
nexttile(layout2h, 1, [1, 3])
hold on
plot(t_dmp, X_init(:, 1), "--", "Color", TrajectoryInit_color, "LineWidth", 1.5)
plot(t_dmp, X_init(:, 2), ":",  "Color", TrajectoryInit_color, "LineWidth", 1.5)
plot(t_dmp, X_opt(:, 1),  "-",  "Color", TrajectoryOpt_color,  "LineWidth", 2)
plot(t_dmp, X_opt(:, 2),  "-.", "Color", TrajectoryOpt_color,  "LineWidth", 2)
hold off
grid on
title("DMP trajectories vs time")
xlabel("$t$ [s]")
legend("$x_{\mathrm{init}}$", "$y_{\mathrm{init}}$", ...
       "$x_{\mathrm{opt}}$", "$y_{\mathrm{opt}}$", ...
       "NumColumns", 2, "Location", "best")

% --- Obstacle perturbation forces (from initial warm-start pass) ---
nexttile(layout2h, 7, [1, 3])
plot(t_dmp, f_obst, "LineWidth", 2)
grid on
title("Initial perturbations ($\mathbf{f}_{\mathrm{obs}}$)")
xlabel("$t$ [s]")
legend("$\mathbf{f}_{\mathrm{obs},x_1}$",...
       "$\mathbf{f}_{\mathrm{obs},x_2}$",...
       "Location", "best")

% --- Instantaneous tracking error comparison ---
nexttile(layout2h, 13, [1, 3])
hold on
plot(t_dmp, err_init, "--", "Color", TrajectoryInit_color, "LineWidth", 1.8)
plot(t_dmp, err_opt,  "-",  "Color", TrajectoryOpt_color,  "LineWidth", 2.2)
hold off
grid on
title("Tracking deviation from ergodic trajectory")
xlabel("$t$ [s]")
ylabel("$\|\mathbf{y}(t) - \mathbf{y}_d(t)\|_2$")
legend("Initial ($\mathbf{Y}_{\mathrm{init}}$)", ...
       "Optimal ($\mathbf{Y}_{\mathrm{opt}}$)", "Location", "best")

% --- 2D Trajectory plane (Y_d, Y_init, Y_opt) ---
nexttile(layout2h, 4, [3, 3])
hold on
for i = 1:numel(Obs)
    Obs_plot = patch(Obs{i}(:, 1), Obs{i}(:, 2), Obstacules_color);
end

Ergtraj_ax = plot(x_Erg, y_Erg, ...
                  "Color", TrajectoryErg_color, "LineWidth", 2.5);
Inittraj_ax = plot(X_init(:, 1), X_init(:, 2), "--", ...
                   "Color", TrajectoryInit_color, "LineWidth", 1.8);
Opttraj_ax = plot(X_opt(:, 1), X_opt(:, 2), "-", ...
                  "Color", TrajectoryOpt_color, "LineWidth", 2.2);

plot(X_opt(1, 1), X_opt(1, 2), "Marker", "square", ...
     "Color", TrajectoryOpt_color, "MarkerSize", 10, "LineWidth", 3)
plot(X_opt(end, 1), X_opt(end, 2), "Marker", "x", ...
     "Color", TrajectoryOpt_color, "MarkerSize", 12, "LineWidth", 3)

legend_handles = [Ergtraj_ax, Inittraj_ax, Opttraj_ax, Obs_plot];
legend_labels  = ["Ergodic ($\mathbf{Y}_d$)", ...
                  "Initial DMP ($\mathbf{Y}_{\mathrm{init}}$)", ...
                  "Optimal DMP ($\mathbf{Y}_{\mathrm{opt}}$)", ...
                  "Obstacles"];

% Highlight any collision or out-of-domain points if present
if any(in_collision_opt)
    Col_ax = plot(X_opt(in_collision_opt, 1), X_opt(in_collision_opt, 2), ...
                  'rx', 'MarkerSize', 12, 'LineWidth', 3);
    legend_handles = [legend_handles, Col_ax];
    legend_labels  = [legend_labels, "Collision ($\mathbf{Y}_{\mathrm{opt}}$)"];
end
if any(out_domain_opt)
    Out_ax = plot(X_opt(out_domain_opt, 1), X_opt(out_domain_opt, 2), ...
                  'ms', 'MarkerSize', 10, 'LineWidth', 2.5);
    legend_handles = [legend_handles, Out_ax];
    legend_labels  = [legend_labels, "Out of $\Omega$"];
end
hold off

xlabel("$x_1$")
ylabel("$x_2$")
xtickformat('%.1f')
ytickformat('%.1f')
axis equal tight
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])
xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])
legend(legend_handles, legend_labels, "Location", "southoutside")

set(findall(fig2h, '-property', 'Interpreter'), 'Interpreter', 'latex')
set(findall(fig2h, '-property', 'TickLabelInterpreter'), ...
    'TickLabelInterpreter', 'latex')
set(findall(fig2h, "-property", "FontSize"), "FontSize", 18)
