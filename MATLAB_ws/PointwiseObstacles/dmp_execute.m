function dmp = dmp_execute(LearntDMP, T_sim)
% =========================================================================
% Inputs:
%   LearntDMP   : DMP structure with parameters and learning results
%   T_sim       : Simulation time (doesn't have to be the same as the
%                 learning part)
%
% Outputs (dmp struct):
%   t_sim       : Simulation time vector
%   x           : Canonical phase variable
%   psi         : RBFs
%   Psi         : Psi Matrix (Psi = psi.*x)
%   f           : Forcing term
%   y           : Position
%   y_dot       : Velocity
%   y_ddot      : Acceleration
% =========================================================================

% Parameters
alpha_z = LearntDMP.alpha_z;
beta_z = LearntDMP.beta_z;
alpha_x = LearntDMP.alpha_x;
n = LearntDMP.n;
n_basis = LearntDMP.n_basis;

y_0 = LearntDMP.y_0;
% y_dot_0 = LearntDMP.y_d_dot(1,:);
y_dot_0 = zeros(1, n);
goal = LearntDMP.goal;
tau = T_sim;
T_s = LearntDMP.T_s;

% Simulation time vector
t_sim = (0:T_s:tau)';
n_steps = length(t_sim);

% Canonical phase variable
x = exp( -alpha_x * t_sim/tau );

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
psi_sum = max(psi_sum, 1e-10);  % avoid division by zero
psi = psi ./ psi_sum;           % normalization

Psi = psi.*x;

% Forcing term
Weights = LearntDMP.Weights;
f = Psi * Weights;

% Initialize
y = zeros(n_steps, n);
y_dot = zeros(n_steps, n);
y_ddot = zeros(n_steps, n);

y(1,:) = y_0;
y_dot(1,:) = y_dot_0; 

% Dynamics update (Euler)
for i = 1:n_steps-1

    y_ddot(i,:) = (alpha_z * (beta_z * (goal - y(i,:)) - ...
                   tau * y_dot(i,:)) + (goal - y_0)*x(i) + ...
                   f(i,:)) / (tau^2);

    y_dot(i+1,:) = y_dot(i,:) + y_ddot(i,:) * T_s;

    y(i+1,:) = y(i,:) + y_dot(i+1,:) * T_s;

end
% y_ddot(end,:) = NaN;



% Output structure
dmp.t_sim = t_sim;
dmp.x = x;
dmp.psi = psi;
dmp.Psi = Psi;
dmp.f = f;
dmp.y = y;
dmp.y_dot = y_dot;
dmp.y_ddot = y_ddot;


end
