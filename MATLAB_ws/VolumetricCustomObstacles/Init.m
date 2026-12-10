%% Search space \Omega = [L_1_l, L_1_u] \times [L_2_l, L_2_u]

n = 2;

L_1_l = 1;
L_1_u = 1.5;

L_2_l = 1;
L_2_u = 1.5;

% Lengths
L_1 = (L_1_u - L_1_l);
L_2 = (L_2_u - L_2_l);

dx_1 = L_1/100;
dx_2 = L_2/100;

% Dimensions \mathbf{x} = [x_1 x_2]^T
x_1 = (L_1_l:dx_1:L_1_u)';
x_2 = (L_2_l:dx_2:L_2_u)';

% Spatial bounds (L_i_l: Lower bounds, L_i_u: Upper bounds)
L_i_l = [L_1_l, L_2_l];
L_i_u = [L_1_u, L_2_u];

[x_1_grid, x_2_grid] = meshgrid(x_1, x_2);

% Discretized search space
Omega = [reshape(x_1_grid,[],1), reshape(x_2_grid,[],1)]; 

%% Custom obstacles

% Sequence of points defining the obstacles
Obs{1} = [1.10, 1.10;
          1.15, 1.15;
          1.20, 1.10;
          1.20, 1.18;
          1.10, 1.17];

Obs{2} = [1.30, 1.30;
          1.33, 1.35;
          1.33, 1.38;
          1.30, 1.35;
          1.27, 1.35;
          1.27, 1.34;
          1.29, 1.32];

% Amplitude on each obstacle
pot_par.A = [250, 250];

% Effective distance of potential field from the obstacle borders
pot_par.r = [0.01, 0.01];

%% Options for potential field

decay_type = "polynomial";    % Decay function "polynomial" (default) or
                              % "gaussian"
decay_p = 3;                  % Order of decay function p >= 2,
                              % (default p = 3)
gamma_t = 1.5;                % Factor of spinning force close to the 
                              % boundaries of obstacles (to make the 
                              % trajectory go around in concavities), if 
                              % gamma_t = 0, then the repulsive force is 
                              % normal to the boundaries
w0 = 0.2;                     % Modulates the repulsive force in the DMP 
                              % due to obstacles depending on the angle 
                              % between the velocity of the robot and the 
                              % normal vector of the boundary, w0 = 1 makes
                              % no modulation.

% Construct the obstacles potential field on the discretized search space
[U, U_smooth, D_min] = getPotentialField(Omega, Obs, pot_par,...
                                  "decay", decay_type, "p", decay_p);

%% DMP learning parameters

par.alpha_z = 250.0;          % Damping gain
par.beta_z = par.alpha_z / 4; % Relative gain
par.alpha_x = 10.0;           % Canonical system gain
par.n_basis = 500;            % Number of basis functions

%% Weight optimization parameters (fmincon)

opt_par.d_safe   = 0.005;     % Minimum clearance from obstacle boundaries
opt_par.d_bound  = 0.0;       % Minimum clearance from domain walls Omega
opt_par.n_knots  = 80;        % Smooth basis knots for residual dW
opt_par.lambda_u = 1e-4;      % Residual magnitude regularization
opt_par.lambda_s = 1e-3;      % Smoothness regularization along knots
opt_par.c_step   = 1;         % Constraint stride (1 = check every time step)
opt_par.max_iter = 150;       % Max SQP iterations
opt_par.convex_decomp = true; % Convex decomposition of obstacles to avoid
                              % singularities

