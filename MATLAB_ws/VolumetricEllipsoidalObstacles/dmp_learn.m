function dmp = dmp_learn(data, par)
% =========================================================================
% Inputs:
%   data   : Nx3 matrix with (t-x-y) time and xy position
%   par         : parameters structure (gains alpha_z, beta_z, alpha_x 
%                 and number of basis functions n_basis)
%
% Outputs (dmp struct):
%   weights     : weights on n dimension (n_basis x n)
%   Psi         : Basis functions matrix Psi = (psi.*x)
%   x           : Canonica phase variable
%   alpha_z     : Damping gain
%   beta_z      : Relative gain
%   alpha_x     : Canonical system gain
%   y_0         : Initial position
%   goal        : Final position
%   tau         : Original manuever duration
%   T_s         : Sampling time
%   t           : Time vector
%   y_d         : Desired trajectory
%   N           : Data points
%   n           : Dimensions
%   y_d_dot     : Desired velocity
%   y_d_ddot    : Desired acceleration
%   f_d         : Target forcing term
%   c_i         : RBFs centers
%   h_i         : RBFs widths
%   psi         : RBFs functions
%   n_basis     : Number of basis functions
% =========================================================================

% Parameters
alpha_z = par.alpha_z;
beta_z = par.beta_z;
alpha_x = par.alpha_x;
n_basis = par.n_basis;

% Extract time and Trajectory
t = data(:,1);
T_s = t(2) - t(1);      % sampling time (constant)
y_d = data(:,2:end);

% Total manuever duration
tau = t(end) - t(1);

% Posiciones inicial y final
y_0 = y_d(1, :);
goal = y_d(end, :);

% Data points
N = size(y_d, 1);

% Dimensions
n = size(y_d, 2);

% ========================
% Derivatives
% ========================

% Velocity
% y_d_dot = zeros(N, n);
% y_d_dot(1, :) = (y_d(2, :) - y_d(1, :)) / (t(2) - t(1));
% for i = 2:N-1
%     y_d_dot(i, :) = (y_d(i+1, :) - y_d(i-1, :)) / (t(i+1) - t(i-1));
% end
% y_d_dot(N, :) = y_d_dot(N-1, :);

y_d_dot = gradient(y_d', T_s)';

% Acceleration
% y_d_ddot = zeros(N, 2);
% y_d_ddot(1, :) = (y_d_dot(2, :) - y_d_dot(1, :)) / (t(2) - t(1));
% for i = 2:N-1
%     y_d_ddot(i, :) = (y_d_dot(i+1, :) - y_d_dot(i-1, :)) / (t(i+1) - t(i-1));
% end
% y_d_ddot(N, :) = y_d_ddot(N-1, :);

y_d_ddot = gradient(y_d_dot', T_s)';

% ========================
% Canonical Phase variable
% ========================
x = exp( -alpha_x * t/tau );

% ========================
% Compute forcing term
% ========================
% Using the second order system equation:
% tau^2*y_ddot = alpha_z(beta_z(g-y)-tau*y_dot) + (g - y_0)x + f(x)

f_d = tau^2 * y_d_ddot - ...
      alpha_z*( beta_z * (goal - y_d) - tau*y_d_dot ) - (goal - y_0).*x;

% ========================
% RBFs
% ========================

% Centers: c_i = exp(-alpha_x * (i-1)/(N-1)) para i = 1, ..., N

i_basis = (1:n_basis)';
c_i = exp( -alpha_x * (i_basis - 1) / (n_basis - 1) );

% Widths: h_i = 1 / (c_(i+1) - c_i)^2) 
% last one equal to the one before: h_N = h_(N-1)

h_i = 1./(diff(c_i).^2);
h_i(end + 1) = h_i(end); 

% RBS matrix Phi (N x n_basis)
psi = zeros(N, n_basis);
for i = 1:N
    for j = 1:n_basis
        psi(i, j) = exp(-h_i(j) * (x(i) - c_i(j))^2);
    end
end

% Normalization
psi_sum = sum(psi, 2);
psi_sum = max(psi_sum, 1e-10);  % avoid division by zero
psi = psi ./ psi_sum;

% Final matrix Psi

Psi = psi.*x;

% For debugging: plot(x, psi) or plot(t, psi) depending on the domain

% ========================
% Weigths solution
% ========================

Weights = zeros(n_basis, n);
lambda = 0;                     % Regularization parameter if needed

for dim = 1:n
    % Solution: w* = (Psi^T * Psi + lambda * I)^{-1} * Psi^T * f_d
    A = Psi'*Psi + lambda*eye(n_basis);
    Weights(:,dim) = (A\(Psi'))*f_d(:,dim);
end

% ========================
% dmp output
% ========================

dmp.Weights = Weights;
dmp.Psi = Psi;
dmp.x = x;
dmp.alpha_z = alpha_z;
dmp.beta_z = beta_z;
dmp.alpha_x = alpha_x;
dmp.y_0 = y_0;
dmp.goal = goal;
dmp.tau = tau;
dmp.T_s = T_s;
dmp.t = t;
dmp.y_d = y_d;
dmp.N = N;
dmp.n = n;
dmp.y_d_dot = y_d_dot;
dmp.y_d_ddot = y_d_ddot;
dmp.f_d = f_d;
dmp.c_i = c_i;
dmp.h_i = h_i;
dmp.psi = psi;
dmp.n_basis = n_basis;

% FOR DEBUGING
% f_approx = Psi * Weights;
% error_mse = mean((f_d - f_approx).^2, 'all');
% 
% fprintf('DMP entrenado:\n');
% fprintf('  - Error MSE (forcing function): %.6f\n\n', error_mse);

end
