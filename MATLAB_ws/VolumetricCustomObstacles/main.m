close all
clear
clc

%% Load data

data = readmatrix("ErgTraj.csv");

Time = data(:, 1);
x_Erg = data(:, 2);
y_Erg = data(:, 3);
X_Erg = [x_Erg, y_Erg];

%% Initializations
Init

%% DMP - Dynamic Movement Primitives

% === Learning Phase ===
LearntDMP = dmp_learn(data, par);

% === Initial Execution Phase (Warm-start with f_obs) ===
ExeDMP_init = dmp_execute(LearntDMP, LearntDMP.tau, Obs, pot_par, ...
                         "decay", decay_type, "p", decay_p, ...
                         "gamma_t", gamma_t, "w0", w0);

% === Minimum-Deviation Weight Optimization (fmincon) ===
OptRes = optimizeDMPWeights(LearntDMP, ExeDMP_init.y, Obs, ...
                            "d_safe", opt_par.d_safe, ...
                            "L_l", L_i_l, ...
                            "L_u", L_i_u, ...
                            "d_bound", opt_par.d_bound, ...
                            "n_knots", opt_par.n_knots, ...
                            "lambda_u", opt_par.lambda_u, ...
                            "lambda_s", opt_par.lambda_s, ...
                            "c_step", opt_par.c_step, ...
                            "max_iter", opt_par.max_iter, ...
                            "convex_decomp", opt_par.convex_decomp,...
                            "display", "iter");

% === Final Execution Phase (Single optimal DMP, no f_obs) ===
ExeDMP_opt = dmp_execute(OptRes.LearntDMP_opt, LearntDMP.tau);

% Extract results
t_dmp  = ExeDMP_opt.t_sim;
X_init = ExeDMP_init.y;
X_opt  = ExeDMP_opt.y;
f_obst = ExeDMP_init.f_obst; % Perturbation from initial reactive execution

% Prints
fprintf("\n=== Optimization Summary ===\n");
fprintf("  Exit flag           : %d\n", OptRes.exitflag);
fprintf("  RMSE initial (f_obs): %.6f\n", OptRes.rmse_init);
fprintf("  RMSE optimal (dW)   : %.6f\n", OptRes.rmse_opt);
fprintf("  Min clearance (opt) : %.6f (target d_safe = %.6f)\n\n", ...
    OptRes.min_dist_opt, opt_par.d_safe);

%% Plot

Plotting

%% Animated plot

% Animation