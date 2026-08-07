close all
clear
clc

%% Initializations
Init

%% Load data

data = readmatrix("data/ErgTraj.csv");

Time = data(:,1);
x_Erg = data(:,2);
y_Erg = data(:,3);

X_Erg = [x_Erg, y_Erg];


%% DMP - Dynamic Movement Primitives

% DMP learning parameters
par.alpha_z = 250.0;        % Damping gain
par.beta_z = par.alpha_z/4; % Relative gain
par.alpha_x = 10.0;         % Canonical system gain
par.n_basis = 500;          % Number of basis functions

% === Learning Phase ===
LearntDMP = dmp_learn(data, par);

% === Execution Phase ===

% Execution with volumetric obstacle avoidance 

% Obstacles definition (rows = obstacles)
obstacles.r = [0.02, 0.05;
               0.025, 0.015];           % Ellipse semi-axis
obstacles.pos = [1.3, 1.2;
                 1.1, 1.2];             % Ellipse centers
obstacles.alpha = [pi/4; 
                   pi/9];               % Ellipse rotation angles

% Potential parameters
pot_par.A = 100;
pot_par.eta = 1;

% Execute DMP with volumetric obstacles avoidance
ExeDMP = dmp_execute_volOA(LearntDMP, LearntDMP.tau, obstacles, pot_par);

% Extract results
t_dmp = ExeDMP.t_sim;
X_dmp = ExeDMP.y;
X_dot_dmp = ExeDMP.y_dot;
X_ddot_dmp = ExeDMP.y_ddot;
f_obst = ExeDMP.f_obst;     % perturbation effects due to obstacles (debug)



%% Plot

Plotting_volOA
