function OptRes = optimizeDMPWeights(LearntDMP, Y_init, Obs, Opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% optimizeDMPWeights solves for a residual weight update dW on LearntDMP
% using fmincon (SQP) with exact analytical objective and constraint
% gradients so that the resulting obstacle-free DMP trajectory minimizes
% deviation from the desired ergodic trajectory Y_d while staying inside
% the search domain Omega = [L_l, L_u] and maintaining clearance d_safe
% from all polygonal obstacles.
%
% To eliminate medial-axis gradient discontinuities in concave obstacle
% regions, non-convex obstacles are decomposed by default into unions of
% convex sub-polygons via decomposeObstaclesConvex.m.
%
% Inputs:
%   LearntDMP : Trained DMP structure returned by dmp_learn.
%   Y_init    : (K x 2) collision-free initial trajectory used as warm-start
%               (e.g., from dmp_execute with getObstacleForce).
%   Obs       : (1 x N) cell array of polygonal obstacle vertices (P_i x 2).
%
% Optional Name-Value Arguments (Opts):
%   d_safe        : Minimum clearance margin to obstacle borders (0.005).
%   L_l           : (1 x 2) lower spatial bounds [L_1_l, L_2_l] (-inf).
%   L_u           : (1 x 2) upper spatial bounds [L_1_u, L_2_u] (+inf).
%   d_bound       : Minimum clearance margin from domain walls (0.0).
%   n_knots       : Number of smooth residual basis knots <= n_basis (80).
%   lambda_u      : Residual magnitude regularization weight (1e-4).
%   lambda_s      : Second-difference smoothness regularization (1e-3).
%   c_step        : Subsampling stride for constraints (1).
%   max_iter      : Maximum SQP iterations for fmincon (150).
%   convex_decomp : Decompose non-convex obstacles into convex pieces
%                   using decomposeObstaclesConvex (default: true).
%   merge_convex  : Merge adjacent triangles into larger convex polygons
%                   when convex_decomp is true (default: true).
%   display       : fmincon display mode (default: "iter").
%
% Output (OptRes struct):
%   LearntDMP_opt     : Copy of LearntDMP with updated optimal .Weights.
%   dW_opt            : (n_basis x 2) optimal residual weights.
%   Y_nom             : (K x 2) nominal DMP trajectory without obstacle terms.
%   Y_warm            : (K x 2) warm-start trajectory before optimization.
%   Y_opt             : (K x 2) optimal collision-free trajectory.
%   Obs_convex        : (1 x M) cell array of convex sub-polygons used in
%                       the nonlinear collision constraints.
%   convex_parent_idx : (1 x M) parent obstacle index for each convex piece.
%   rmse_init         : Tracking RMSE of Y_init vs Y_d.
%   rmse_opt          : Tracking RMSE of Y_opt vs Y_d.
%   min_dist_opt      : Minimum signed distance of Y_opt across Obs.
%   min_wall_opt      : Minimum margin of Y_opt to the walls of Omega.
%   exitflag          : fmincon exit flag.
%   output            : fmincon output structure.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

arguments
    LearntDMP (1, 1) struct
    Y_init (:, 2) double
    Obs (1, :) cell
    Opts.d_safe (1, 1) double {mustBeNonnegative} = 0.005
    Opts.L_l (1, 2) double = [-inf, -inf]
    Opts.L_u (1, 2) double = [inf, inf]
    Opts.d_bound (1, 1) double {mustBeNonnegative} = 0.0
    Opts.n_knots (1, 1) double {mustBeInteger, mustBePositive} = 80
    Opts.lambda_u (1, 1) double {mustBeNonnegative} = 1e-4
    Opts.lambda_s (1, 1) double {mustBeNonnegative} = 1e-3
    Opts.c_step (1, 1) double {mustBeInteger, mustBePositive} = 1
    Opts.max_iter (1, 1) double {mustBeInteger, mustBePositive} = 150
    Opts.convex_decomp (1, 1) logical = true
    Opts.merge_convex (1, 1) logical = true
    Opts.display (1, 1) string = "iter"
end

% Extract DMP parameters
alpha_z = LearntDMP.alpha_z;
beta_z  = LearntDMP.beta_z;
alpha_x = LearntDMP.alpha_x;
n_basis = LearntDMP.n_basis;
y_0     = LearntDMP.y_0;
goal    = LearntDMP.goal;
tau     = LearntDMP.tau;
T_s     = LearntDMP.T_s;
h_i     = LearntDMP.h_i;
c_i     = LearntDMP.c_i;
Weights = LearntDMP.Weights;

% Simulation grid matching dmp_execute
t_sim = (0:T_s:tau)';
n_steps = length(t_sim);
x = exp(-alpha_x * t_sim / tau);

% Align Y_d and Y_init to t_sim if needed
t_ref = LearntDMP.t - LearntDMP.t(1);
if size(LearntDMP.y_d, 1) == n_steps
    Y_d = LearntDMP.y_d;
else
    Y_d = interp1(t_ref, LearntDMP.y_d, t_sim, "pchip");
end

if size(Y_init, 1) ~= n_steps
    t_init = linspace(0, tau, size(Y_init, 1))';
    Y_init = interp1(t_init, Y_init, t_sim, "pchip");
end

% Compute RBF matrix Psi (n_steps x n_basis) identically to dmp_execute
psi = zeros(n_steps, n_basis);
for i = 1:n_steps
    for j = 1:n_basis
        psi(i, j) = exp(-h_i(j) * (x(i) - c_i(j))^2);
    end
end
psi_sum = max(sum(psi, 2), 1e-10);
Psi = (psi ./ psi_sum) .* x;

% 1) Nominal trajectory Y_nom (f_obst = 0) and exact linear sensitivity M
f_nom = Psi * Weights;
Y_nom = zeros(n_steps, 2);
Y_nom_dot = zeros(n_steps, 2);
Y_nom(1, :) = y_0;

M = zeros(n_steps, n_basis);
M_dot = zeros(n_steps, n_basis);

for i = 1:(n_steps - 1)
    y_ddot = (alpha_z * (beta_z * (goal - Y_nom(i, :)) - ...
              tau * Y_nom_dot(i, :)) + (goal - y_0) * x(i) + ...
              f_nom(i, :)) / (tau^2);
    Y_nom_dot(i + 1, :) = Y_nom_dot(i, :) + y_ddot * T_s;
    Y_nom(i + 1, :)     = Y_nom(i, :) + Y_nom_dot(i + 1, :) * T_s;

    m_ddot = (alpha_z * (-beta_z * M(i, :) - tau * M_dot(i, :)) + ...
              Psi(i, :)) / (tau^2);
    M_dot(i + 1, :) = M_dot(i, :) + m_ddot * T_s;
    M(i + 1, :)     = M(i, :) + M_dot(i + 1, :) * T_s;
end

% 2) Phase-compensated scaling S and smooth knot basis B (n_basis x n_knots)
s_vec = (alpha_z * beta_z) ./ c_i;
n_knots = min(Opts.n_knots, n_basis);

if n_knots < n_basis
    s_fine = linspace(0, 1, n_basis)';
    s_coarse = linspace(0, 1, n_knots)';
    ds = 1 / (n_knots - 1);
    sigma_b = 0.75 * ds;

    B = zeros(n_basis, n_knots);
    for j = 1:n_basis
        for m = 1:n_knots
            B(j, m) = exp(-0.5 * ((s_fine(j) - s_coarse(m)) / sigma_b)^2);
        end
    end
    B = B ./ sum(B, 2);
else
    B = eye(n_basis);
end

% Effective sensitivity: Y(U) = Y_nom + M_eff * U, with dW = s_vec .* (B * U)
SB = s_vec .* B;
M_eff = M * SB;

% Regularization matrix R_reg
if n_knots >= 3
    D2 = zeros(n_knots - 2, n_knots);
    for m = 1:(n_knots - 2)
        D2(m, m)     =  1;
        D2(m, m + 1) = -2;
        D2(m, m + 2) =  1;
    end
    R_reg = (Opts.lambda_u / n_knots) * eye(n_knots) + ...
            (Opts.lambda_s / n_knots) * (D2' * D2);
else
    R_reg = (Opts.lambda_u / n_knots) * eye(n_knots);
end

% 3) Warm-start U0 via regularized least-squares fit to Y_init - Y_nom
MtM = M_eff' * M_eff;
reg_init = 1e-5 * (trace(MtM) / n_knots);
U0 = (MtM + reg_init * eye(n_knots)) \ (M_eff' * (Y_init - Y_nom));
Y_warm = Y_nom + M_eff * U0;

% 4) Convex decomposition of polygonal obstacles for C^1 exterior gradients
if Opts.convex_decomp && ~isempty(Obs)
    [Obs_con, parent_idx] = decomposeObstaclesConvex(Obs, ...
                                "merge", Opts.merge_convex);
else
    Obs_con = Obs;
    parent_idx = 1:numel(Obs);
end

% Constraint time indices (skip k = 1 since y_0 is fixed with M(1,:) = 0)
idx_c = (2:Opts.c_step:n_steps)';
if idx_c(end) ~= n_steps
    idx_c(end + 1) = n_steps;
end
n_c = length(idx_c);
num_obs_orig = numel(Obs);
num_con = numel(Obs_con);
M_eff_c = M_eff(idx_c, :);
Y_nom_c = Y_nom(idx_c, :);
E_nom = Y_nom - Y_d;

% 5) Linear inequality constraints for domain Omega: L_l <= Y(U) <= L_u
% Protect bounds in case y_0 or goal sits right on a domain wall
eff_L_l = min(Opts.L_l + Opts.d_bound, min(y_0, goal));
eff_L_u = max(Opts.L_u - Opts.d_bound, max(y_0, goal));

A_blocks = cell(4, 1);
b_blocks = cell(4, 1);
n_lin = 0;

if isfinite(eff_L_u(1))
    n_lin = n_lin + 1;
    A_blocks{n_lin} = [M_eff_c, zeros(n_c, n_knots)];
    b_blocks{n_lin} = eff_L_u(1) - Y_nom_c(:, 1);
end
if isfinite(eff_L_l(1))
    n_lin = n_lin + 1;
    A_blocks{n_lin} = [-M_eff_c, zeros(n_c, n_knots)];
    b_blocks{n_lin} = Y_nom_c(:, 1) - eff_L_l(1);
end
if isfinite(eff_L_u(2))
    n_lin = n_lin + 1;
    A_blocks{n_lin} = [zeros(n_c, n_knots), M_eff_c];
    b_blocks{n_lin} = eff_L_u(2) - Y_nom_c(:, 2);
end
if isfinite(eff_L_l(2))
    n_lin = n_lin + 1;
    A_blocks{n_lin} = [zeros(n_c, n_knots), -M_eff_c];
    b_blocks{n_lin} = Y_nom_c(:, 2) - eff_L_l(2);
end

if n_lin > 0
    A_ineq = vertcat(A_blocks{1:n_lin});
    b_ineq = vertcat(b_blocks{1:n_lin});
else
    A_ineq = [];
    b_ineq = [];
end

% 6) Solve nonlinear optimization with fmincon (SQP + exact gradients)
u0_vec = [U0(:, 1); U0(:, 2)];

fmin_opts = optimoptions("fmincon", ...
    "Algorithm", "sqp", ...
    "SpecifyObjectiveGradient", true, ...
    "SpecifyConstraintGradient", true, ...
    "MaxIterations", Opts.max_iter, ...
    "MaxFunctionEvaluations", 25000, ...
    "OptimalityTolerance", 1e-6, ...
    "ConstraintTolerance", 1e-5, ...
    "StepTolerance", 1e-8, ...
    "Display", Opts.display);

if num_con > 0
    nonlcon_handle = @nonlconFun;
else
    nonlcon_handle = [];
end

[u_opt, ~, exitflag, output] = fmincon(@objFun, u0_vec, A_ineq, b_ineq, ...
                                       [], [], [], [], nonlcon_handle, ...
                                       fmin_opts);

% 7) Reconstruct optimal residual weights and full DMP structure
U_opt = reshape(u_opt, n_knots, 2);
dW_opt = SB * U_opt;
Y_opt = Y_nom + M_eff * U_opt;

LearntDMP_opt = LearntDMP;
LearntDMP_opt.Weights = Weights + dW_opt;

% Diagnostics: RMSE, minimum obstacle clearance, and minimum wall margin
rmse_init = sqrt(mean(sum((Y_init - Y_d).^2, 2)));
rmse_opt  = sqrt(mean(sum((Y_opt  - Y_d).^2, 2)));

min_dist_opt = inf;
for i = 1:num_obs_orig
    poly = Obs{i};
    in_obs = inpolygon(Y_opt(:, 1), Y_opt(:, 2), poly(:, 1), poly(:, 2));
    d_signed = pointToPolygonDist(Y_opt, poly, in_obs, "signed", true);
    min_dist_opt = min(min_dist_opt, min(d_signed));
end

wall_margins = [min(Y_opt(:, 1) - Opts.L_l(1)), ...
                min(Opts.L_u(1) - Y_opt(:, 1)), ...
                min(Y_opt(:, 2) - Opts.L_l(2)), ...
                min(Opts.L_u(2) - Y_opt(:, 2))];
min_wall_opt = min(wall_margins);

% Pack output structure
OptRes.LearntDMP_opt     = LearntDMP_opt;
OptRes.dW_opt            = dW_opt;
OptRes.Y_nom             = Y_nom;
OptRes.Y_warm            = Y_warm;
OptRes.Y_opt             = Y_opt;
OptRes.Obs_convex        = Obs_con;
OptRes.convex_parent_idx = parent_idx;
OptRes.rmse_init         = rmse_init;
OptRes.rmse_opt          = rmse_opt;
OptRes.min_dist_opt      = min_dist_opt;
OptRes.min_wall_opt      = min_wall_opt;
OptRes.exitflag          = exitflag;
OptRes.output            = output;

    % --- Nested objective function with exact analytical gradient ---
    function [J, g_vec] = objFun(u_vec)
        U_mat = reshape(u_vec, n_knots, 2);
        E = E_nom + M_eff * U_mat;

        J_track = sum(E.^2, "all") / n_steps;
        J_reg   = sum(U_mat .* (R_reg * U_mat), "all");
        J = J_track + J_reg;

        if nargout > 1
            grad_U = (2 / n_steps) * (M_eff' * E) + 2 * (R_reg * U_mat);
            g_vec = [grad_U(:, 1); grad_U(:, 2)];
        end
    end

    % --- Nested obstacle avoidance constraints with exact Jacobian ---
    function [c, ceq, GC, GCeq] = nonlconFun(u_vec)
        U_mat = reshape(u_vec, n_knots, 2);
        Y_c = Y_nom_c + M_eff_c * U_mat;

        c = zeros(n_c * num_con, 1);
        ceq = [];

        if nargout > 2
            GC = zeros(2 * n_knots, n_c * num_con);
            GCeq = [];
        end

        for piece_idx = 1:num_con
            poly_m = Obs_con{piece_idx};
            in_m = inpolygon(Y_c(:, 1), Y_c(:, 2), poly_m(:, 1), poly_m(:, 2));

            col_start = (piece_idx - 1) * n_c + 1;
            col_end   = piece_idx * n_c;

            if nargout > 2
                [d_m, grad_d] = pointToPolygonDist(Y_c, poly_m, in_m, ...
                                                   "signed", true);
                c(col_start:col_end) = Opts.d_safe - d_m;

                GC(1:n_knots, col_start:col_end) = ...
                    -(M_eff_c' .* grad_d(:, 1)');
                GC((n_knots + 1):(2 * n_knots), col_start:col_end) = ...
                    -(M_eff_c' .* grad_d(:, 2)');
            else
                d_m = pointToPolygonDist(Y_c, poly_m, in_m, "signed", true);
                c(col_start:col_end) = Opts.d_safe - d_m;
            end
        end
    end

end
