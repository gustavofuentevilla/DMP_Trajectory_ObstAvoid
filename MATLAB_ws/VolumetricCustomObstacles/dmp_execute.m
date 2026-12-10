function dmp = dmp_execute(LearntDMP, T_sim, Obs, pot_par, Opts)
% =========================================================================
% Inputs:
%   LearntDMP : DMP structure with parameters and learning results
%   T_sim     : Simulation time
%   Obs       : (1 x N) cell array of polygonal obstacles (P_i x 2)
%   pot_par   : Potential field parameters structure (.A and .r)
%
% Optional Name-Value Arguments (Opts):
%   decay     : "polynomial" (default) | "gaussian"
%   p         : Positive exponent for "polynomial" decay (default: 3)
%   gamma_t   : Tangential sliding gain to escape concavities (default: 1.5)
%   w0        : Velocity modulation floor in [0, 1] (default: 0.4)
% =========================================================================

arguments
    LearntDMP (1, 1) struct
    T_sim (1, 1) double {mustBePositive}
    Obs (1, :) cell = {}
    pot_par (1, 1) struct = struct('A', [], 'r', [])
    Opts.decay (1, 1) string {mustBeMember(Opts.decay, ...
                              ["polynomial", "gaussian"])} = "polynomial"
    Opts.p (1, 1) double {mustBePositive} = 3
    Opts.gamma_t (1, 1) double {mustBeNonnegative} = 1.5
    Opts.w0 (1, 1) double {mustBeInRange(Opts.w0, 0, 1)} = 0.4
end

% Parameters
alpha_z = LearntDMP.alpha_z;
beta_z = LearntDMP.beta_z;
alpha_x = LearntDMP.alpha_x;
n = LearntDMP.n;
n_basis = LearntDMP.n_basis;

y_0 = LearntDMP.y_0;
y_dot_0 = zeros(1, n);
goal = LearntDMP.goal;
tau = T_sim;
T_s = LearntDMP.T_s;

% Simulation time vector
t_sim = (0:T_s:tau)';
n_steps = length(t_sim);

% Canonical phase variable
x = exp(-alpha_x * t_sim / tau);

% RBFs (same parameters as training step)
h_i = LearntDMP.h_i;
c_i = LearntDMP.c_i;

psi = zeros(n_steps, n_basis);
for i = 1:n_steps
    for j = 1:n_basis
        psi(i, j) = exp(-h_i(j) * (x(i) - c_i(j))^2);
    end
end

psi_sum = sum(psi, 2);
psi_sum = max(psi_sum, 1e-10);
psi = psi ./ psi_sum;

Psi = psi .* x;

% Forcing term
Weights = LearntDMP.Weights;
f = Psi * Weights;

% Initialize
f_obst = zeros(n_steps, n);
y = zeros(n_steps, n);
y_dot = zeros(n_steps, n);
y_ddot = zeros(n_steps, n);

y(1, :) = y_0;
y_dot(1, :) = y_dot_0;

% Latched steering direction per obstacle (+1 CCW, -1 CW, 0 inactive)
steer_dir = zeros(1, numel(Obs));

% Dynamics update (Euler)
for i = 1:n_steps-1

    % Compute normal + tangential velocity-modulated obstacle force
    [f_obst(i, :), steer_dir] = getObstacleForce(y(i, :), y_dot(i, :), ...
                                Obs, pot_par, steer_dir, ...
                                "decay", Opts.decay, "p", Opts.p, ...
                                "gamma_t", Opts.gamma_t, "w0", Opts.w0);

    % Integrate dynamics for DMP
    y_ddot(i, :) = (alpha_z * (beta_z * (goal - y(i, :)) - ...
                    tau * y_dot(i, :)) + (goal - y_0) * x(i) + ...
                    f(i, :) + f_obst(i, :)) / (tau^2);

    y_dot(i+1, :) = y_dot(i, :) + y_ddot(i, :) * T_s;
    y(i+1, :) = y(i, :) + y_dot(i+1, :) * T_s;

end

y_ddot(end, :) = NaN;
f_obst(end, :) = NaN;

% Output structure
dmp.t_sim = t_sim;
dmp.x = x;
dmp.psi = psi;
dmp.Psi = Psi;
dmp.f = f;
dmp.y = y;
dmp.y_dot = y_dot;
dmp.y_ddot = y_ddot;
dmp.f_obst = f_obst;

end