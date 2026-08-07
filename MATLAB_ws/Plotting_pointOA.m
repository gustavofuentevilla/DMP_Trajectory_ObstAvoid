%% Plotting

RealDef_color = "black";
TrajectoryErg_color = "black";
TrajectoryDMP_color = hex2rgb("#d94801");
Obstacules_color = hex2rgb("#810f7c");

% Figure 1
fig1h = figure(1);
layout1h = tiledlayout(fig1h, 1, 1);

nexttile(layout1h)

obst_plot = plot(P(:,1), P(:,2), '*',...
            "MarkerSize", 15, "Color",Obstacules_color, "LineWidth",3);

xtickformat('%.1f')
ytickformat('%.1f')
axis equal tight
xlim([L_1_l, L_1_u])
ylim([L_2_l, L_2_u])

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

xticks([L_1_l, L_1_u])
yticks([L_2_l, L_2_u])

legend([obst_plot, Ergtraj_ax, DMPtraj_ax],...
        ["Point-wise Obstacles", "Reference Trajectory", "DMP trajectory"])

layout1h.TileSpacing = 'tight';
layout1h.Padding = 'tight';

set(findall(fig1h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig1h,'-property','TickLabelInterpreter'), ...
    'TickLabelInterpreter','latex')
set(findall(fig1h, "-property", "FontSize"), "FontSize", 22)
colormap(brewermap(15,"-Blues"))

% Figure 2 (DMP details)

fig2h = figure(2);
layout2h = tiledlayout(fig2h, "vertical");

nexttile
ErgXtime_plot = plot(Time, X_Erg, "--", "LineWidth",3);
grid on
hold on
dmpXtime_plot = plot(t_dmp, X_dmp, "LineWidth", 2);
dmpXtime_plot(1).Color = ErgXtime_plot(1).Color;
dmpXtime_plot(2).Color = ErgXtime_plot(2).Color;
xlabel('Time [s]')
ylabel('Position [m]')
title("DMP position")
legend("$x_{1,d}$", "$x_{2,d}$", "DMP $x_1$", "DMP $x_2$",...
        "Location","northeastoutside")
hold off

nexttile
desVel_plot = plot(Time, LearntDMP.y_d_dot, "--", "LineWidth",3);
desVel_plot(1).Color = ErgXtime_plot(1).Color;
desVel_plot(2).Color = ErgXtime_plot(2).Color;
grid on
hold on
dmpVel_plot = plot(t_dmp, X_dot_dmp, "LineWidth",2);
dmpVel_plot(1).Color = ErgXtime_plot(1).Color;
dmpVel_plot(2).Color = ErgXtime_plot(2).Color;
xlabel('Time [s]')
ylabel('Velocity [m/s]')
title("DMP Velocities")
legend("$\dot{x}_{1,d}$","$\dot{x}_{2,d}$","DMP $\dot{x}_1$", "DMP $\dot{x}_2$",...
        "Location","northeastoutside")
hold off

nexttile
desAcc_plot = plot(Time, LearntDMP.y_d_ddot, "--", "LineWidth",3);
desAcc_plot(1).Color = ErgXtime_plot(1).Color;
desAcc_plot(2).Color = ErgXtime_plot(2).Color;
grid on
hold on
dmpAcc_plot = plot(t_dmp, X_ddot_dmp, "LineWidth",2);
dmpAcc_plot(1).Color = ErgXtime_plot(1).Color;
dmpAcc_plot(2).Color = ErgXtime_plot(2).Color;
xlabel('Time [s]')
ylabel('Acceleration [m/s^2]')
title("DMP Accelerations")
legend("$\ddot{x}_{1,d}$","$\ddot{x}_{2,d}$","DMP $\ddot{x}_1$", "DMP $\ddot{x}_2$",...
        "Location","northeastoutside")
hold off


set(findall(fig2h,'-property','Interpreter'),'Interpreter','latex') 
set(findall(fig2h,'-property','TickLabelInterpreter'), ...
    'TickLabelInterpreter','latex')
set(findall(fig2h, "-property", "FontSize"), "FontSize", 22)


