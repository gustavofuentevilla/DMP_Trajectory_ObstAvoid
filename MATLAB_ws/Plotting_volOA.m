
% Compute exact ellipse to compare with ispotential ellipse (for debug)
% Obst = computeEllipse(obstacles);

% Define elliptic obstacle isopotential (Canonical Ellipse)
% C_x = sum( ((Omega - obstacles.pos) ./ obstacles.r).^2, 2) - 1; 

% Compute elliptic obstacle isopotential over the whole space for plotting 
% (General translated and rotated ellipse)
C_x = isopotentialEllipse(Omega, obstacles);

% Compute Static Potential
U_x = staticPotentialFunc(C_x, pot_par);

n_obst = size(obstacles.pos, 1);
Obst_c = cell(1, n_obst);
% Obstacles characterized from isopotential (level curve at zero)
for i = 1:n_obst
    Obst_c{i} = contour(x_1_grid, x_2_grid, ...
                    reshape(C_x(:,i), length(x_2), length(x_1)),...
                    [0, 0])';
    Obst_c{i}(1,:) = [];
end

% Plot figures

TrajectoryErg_color = "black";
TrajectoryDMP_color = hex2rgb("#d94801");
Obstacules_color = hex2rgb("#810f7c");

fig1h = figure(1);
layout1h = tiledlayout(fig1h, n_obst, 3);

for i = 1:n_obst
    nexttile(layout1h);
    surf(x_1_grid, x_2_grid, ...
                reshape(C_x(:,i), length(x_2), length(x_1)),...
                "EdgeColor","none", "FaceColor","interp");
    title("Isopotential, obstacle " + i)
    xtickformat('%.1f')
    ytickformat('%.1f')
    xlabel("$x_1$")
    ylabel("$x_2$")
    zlabel("$C(x)$")
    xlim([L_1_l, L_1_u])
    ylim([L_2_l, L_2_u])
    xticks([L_1_l, L_1_u])
    yticks([L_2_l, L_2_u])
    colormap(parula(15));
    
    nexttile(layout1h);
    surf(x_1_grid, x_2_grid, ...
                reshape(U_x(:,i), length(x_2), length(x_1)),...
                "EdgeAlpha", 0.2);
                % "EdgeColor","none", "FaceColor","interp");
    title("Static Potential, obstacle " + i)
    xtickformat('%.1f')
    ytickformat('%.1f')
    xlabel("$x_1$")
    ylabel("$x_2$")
    zlabel("$U(x)$")
    xlim([L_1_l, L_1_u])
    ylim([L_2_l, L_2_u])
    % zlim([-10, 10])
    xticks([L_1_l, L_1_u])
    yticks([L_2_l, L_2_u])
    colormap(parula(15));

    [px_1,px_2] = gradient(reshape(U_x(:,i), length(x_2), length(x_1)),...
                       dx_1, dx_2);

    nexttile(layout1h);
    pcolor(x_1_grid, x_2_grid, ...
                reshape(U_x(:,i), length(x_2), length(x_1)),...
                "EdgeColor","none", "FaceColor","interp");
    hold on
    %obstacles
    patch(Obst_c{i}(:,1), Obst_c{i}(:,2), Obstacules_color)
    % Grad(U(x))
    quiver(x_1, x_2, px_1, px_2, 2,...
           "black", "LineWidth", 2)
    hold off
    title("Plane")
    xlabel("$x_1$")
    ylabel("$x_2$")
    xtickformat('%.1f')
    ytickformat('%.1f')
    axis equal tight
    xlim([L_1_l, L_1_u])
    ylim([L_2_l, L_2_u])
    xticks([L_1_l, L_1_u])
    yticks([L_2_l, L_2_u])
    legend(["$U(x)$","Obstacle " + i, "$\nabla_x~U(x)$"])
    colormap(parula(15));
end

set(findall(fig1h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig1h,'-property','TickLabelInterpreter'), ...
    'TickLabelInterpreter','latex')
set(findall(fig1h, "-property", "FontSize"), "FontSize", 22)

% Plot final trajectories

fig2h = figure(2);
layout2h = tiledlayout(fig2h, 3, 6);

nexttile(layout2h, 1, [1,3])
plot(t_dmp, X_dmp, "LineWidth", 2)
grid on
title("DMP trajectory")
legend("$x_e$", "$y_e$")

nexttile(layout2h, 7, [1,3])
plot(t_dmp, f_obst, "LineWidth", 2)
grid on
title("Perturbations due to obstacle potentials")
legend("$\sum\varphi_x$", "$\sum\varphi_y$")

nexttile(layout2h, 4, [3,3])
for i = 1:n_obst
    Obst_plot = patch(Obst_c{i}(:,1), Obst_c{i}(:,2), Obstacules_color);
end

hold on

Ergtraj_ax = plot(x_Erg, y_Erg,...
               "Color", TrajectoryErg_color,'LineWidth',3);
DMPtraj_ax = plot(X_dmp(:,1), X_dmp(:,2),...
                "Color", TrajectoryDMP_color, "LineWidth",1.5);
plot(X_dmp(1,1), X_dmp(1,2), "Marker","square",...
    "Color",TrajectoryDMP_color, "MarkerSize",10, "LineWidth", 4)
plot(X_dmp(end,1), X_dmp(end,2), "Marker","x",...
    "Color",TrajectoryDMP_color, "MarkerSize",12, "LineWidth", 3)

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

legend([Ergtraj_ax, DMPtraj_ax, Obst_plot],...
        ["Ergodic trajectory", "DMP trajectory", "Volumetric Obstacles"])

set(findall(fig2h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig2h,'-property','TickLabelInterpreter'), ...
    'TickLabelInterpreter','latex')
set(findall(fig2h, "-property", "FontSize"), "FontSize", 22)

