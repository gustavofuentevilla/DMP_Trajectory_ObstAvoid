%% Animation script (Figure 1 layout from Charts.m, 1 and 2 order agents)

% Downsample frames directly (no while-loop reallocation)
maxFrames = 1000;
N_total   = length(t_dmp);
idx_anim  = round(linspace(1, N_total, min(N_total, maxFrames)))';

% Separate only the variables needed
t_dmp_anim   = t_dmp(idx_anim);
X_dmp_anim   = X_dmp(idx_anim, :);
fobst_anim   = f_obst(idx_anim, :);

% Colors
TrajectoryErg_color = "black";
TrajectoryDMP_color = hex2rgb("#d94801");
Obstacules_color = hex2rgb("#810f7c");
f_obst_color = "blue";

%% Plots structure (First frame)

figAnimh = figure;
U_s_anim_plot = pcolor(x_1_grid, x_2_grid,...
                reshape(U_smooth, length(x_2), length(x_1)), ...
                "EdgeColor", "none", "FaceColor", "interp");
hold on
for i = 1:length(Obs)
    Obs_anim_plot = patch(Obs{i}(:,1), Obs{i}(:,2), Obstacules_color,...
                    "FaceAlpha", 0.7);
end

Ergtraj_anim_plot = plot(x_Erg, y_Erg, "--", ...
                        "Color", TrajectoryErg_color, 'LineWidth', 3);
DMPtraj_anim_plot = plot(X_dmp_anim(1,1), X_dmp_anim(1,2), ...
                        "Color", TrajectoryDMP_color, "LineWidth", 2);
plot(X_dmp_anim(1,1), X_dmp_anim(1,2), "Marker", "square", ...
    "Color", TrajectoryDMP_color, "MarkerSize", 10, "LineWidth", 3,...
    "MarkerFaceColor",TrajectoryDMP_color)
current_traj_plot = plot(X_dmp_anim(1,1), X_dmp_anim(1,2), "Marker", "o",...
                        "Color", TrajectoryDMP_color,...
                        "MarkerSize", 10, "LineWidth", 3,...
                        "MarkerFaceColor",TrajectoryDMP_color);
% Initialize repulsive-force visualization
forceScale = 0.00001;
forceVectorPlot = quiver(X_dmp_anim(1,1), X_dmp_anim(1,2), ...
    forceScale * fobst_anim(1,1), forceScale * fobst_anim(1,2), ...
    "Color", f_obst_color, "LineWidth", 2, "MaxHeadSize", 1);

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

legend([U_s_anim_plot, Obs_anim_plot, Ergtraj_anim_plot,...
        DMPtraj_anim_plot, forceVectorPlot], ...
    {"$U_s(x)$", "Obstacles", "Ergodic trajectory", "DMP trajectory",...
    "$\mathbf{f}_{\mathrm{obs}}(y, \dot{y})$"}, ...
    "Location", "bestoutside")

colormap(figAnimh, brewermap(15, "Purples"))

set(findall(figAnimh, "-property", "Interpreter"), "Interpreter", "latex")
set(findall(figAnimh, "-property", "TickLabelInterpreter"), ...
    "TickLabelInterpreter", "latex")
set(findall(figAnimh, "-property", "FontSize"), "FontSize", 16)

%% Animation Loop

for i = 2:length(t_dmp_anim)

    % Update trajectory
    DMPtraj_anim_plot.XData(end + 1) = X_dmp_anim(i,1);
    DMPtraj_anim_plot.YData(end + 1) = X_dmp_anim(i,2);
    current_traj_plot.XData = X_dmp_anim(i,1);
    current_traj_plot.YData = X_dmp_anim(i,2);

    % Update repulsive force
    forceVectorPlot.XData = X_dmp_anim(i,1);
    forceVectorPlot.YData = X_dmp_anim(i,2);
    forceVectorPlot.UData = forceScale * fobst_anim(i,1);
    forceVectorPlot.VData = forceScale * fobst_anim(i,2);

    pause(0.01)

end