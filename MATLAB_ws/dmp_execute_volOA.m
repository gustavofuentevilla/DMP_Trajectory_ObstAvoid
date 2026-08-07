function dmp = dmp_execute_volOA(LearntDMP, T_sim, obstacles, pot_par)
% =========================================================================
% Inputs:
%   LearntDMP   : DMP structure with parameters and learning results
%   T_sim       : Simulation time (doesn't have to be the same as the
%                 learning part)
%   obstacules  : n Elliptical obstacules description structure
%       pos     : position of obstacles (n x 2)
%       r       : semi-axis radius of elliptical obstacles (n x 2)
%       alpha   : rotation angle of ellipsoids (n x 1)
%
%   pot_par     : Potential parameters structure
%       A       : Gain (1 x 1)
%       eta     : Gain (1 x 1)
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
h = 1e-6; % Paso de discretización para el gradiente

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
f_obst = zeros(n_steps, n);
y = zeros(n_steps, n);
y_dot = zeros(n_steps, n);
y_ddot = zeros(n_steps, n);

y(1,:) = y_0;
y_dot(1,:) = y_dot_0; 

% Dynamics update (Euler)
for i = 1:n_steps-1
    
    % --------Compute isopotential and static potential in current position
    % column number = obstacle number
    % C_x = isopotentialEllipse(y(i,:), obstacles);
    % U_x = staticPotentialFunc(C_x, pot_par);

    % --------Compute gradient on static potential at current position
    % perturbations on current position
    y_x1_fwd = [y(i,1) + h, y(i,2)];
    y_x1_bwd = [y(i,1) - h, y(i,2)];

    y_x2_fwd = [y(i,1), y(i,2) + h];
    y_x2_bwd = [y(i,1), y(i,2) - h];

    % compute potential in perturbed positions
    C_x1_fwd = isopotentialEllipse(y_x1_fwd, obstacles);
    C_x1_bwd = isopotentialEllipse(y_x1_bwd, obstacles);
    U_x1_fwd = staticPotentialFunc(C_x1_fwd, pot_par);
    U_x1_bwd = staticPotentialFunc(C_x1_bwd, pot_par);

    C_x2_fwd = isopotentialEllipse(y_x2_fwd, obstacles);
    C_x2_bwd = isopotentialEllipse(y_x2_bwd, obstacles);
    U_x2_fwd = staticPotentialFunc(C_x2_fwd, pot_par);
    U_x2_bwd = staticPotentialFunc(C_x2_bwd, pot_par);

    % Finite differences
    dU_dx1 = (U_x1_fwd - U_x1_bwd) / (2*h);
    dU_dx2 = (U_x2_fwd - U_x2_bwd) / (2*h);

    % Gradient (Row number = obstacle number,
    % columns are the components of the gradient in current position "y")
    grad_U = [dU_dx1', dU_dx2'];

    % ------------ Perturbation term
    varphi = -grad_U;

    f_obst(i,:) = sum(varphi, 1); % sum the effect of all obstacles

    % Integrate dynamics for DMP
    y_ddot(i,:) = (alpha_z * (beta_z * (goal - y(i,:)) - ...
                   tau * y_dot(i,:)) + (goal - y_0)*x(i) + ...
                   f(i,:) + f_obst(i,:)) / (tau^2);

    y_dot(i+1,:) = y_dot(i,:) + y_ddot(i,:) * T_s;

    y(i+1,:) = y(i,:) + y_dot(i+1,:) * T_s;

end

y_ddot(end,:) = NaN;
f_obst(end,:) = NaN;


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

