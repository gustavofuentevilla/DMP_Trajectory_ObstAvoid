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

% Parámetros del DMP
par.alpha_z = 250.0;        % Damping gain
par.beta_z = par.alpha_z/4;     % Relative gain
par.alpha_x = 10.0;         % Canonical system gain
par.n_basis = 500;          % Number of basis functions

% === Learning Phase ===
LearntDMP = dmp_learn(data, par);

% === Execution Phase ===
% obstacule positions
p_1 = [1.20, 1.25];
p_2 = [1.35, 1.30];
P = [p_1; p_2];

% Ideal DMP execution
% ExeDMP = dmp_execute(LearntDMP, LearntDMP.tau);

% DMP execution with obstacule avoidance
ExeDMP = dmp_execute_pointOA(LearntDMP, LearntDMP.tau, P);

% Extract results
t_dmp = ExeDMP.t_sim;
X_dmp = ExeDMP.y;
X_dot_dmp = ExeDMP.y_dot;
X_ddot_dmp = ExeDMP.y_ddot;


%% Plotting

Plotting_pointOA
