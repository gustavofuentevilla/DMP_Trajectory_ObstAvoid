function U = staticPotentialFunc(C_x, parameters)
% =========================================================================
% Inputs:
%   C_x         : Isopotential Function, k points, n obstacles (k x n)
%   parameters  : Parameters structure
%       A       : Gain (1 x 1)
%       eta     : Gain (1 x 1)
%
% Outputs:
%   U           : Potential (k x n)
%
% =========================================================================

A = parameters.A;
eta = parameters.eta;
    
U = A*exp(-eta*C_x) ./ C_x;

% Computation of potential U over the obstacles
IsInObst = C_x < 1;

% U(IsInObst) = A*exp(-eta*C_x(IsInObst).^(1 + 1/eta));

% Constant potential on the obstacles
U(IsInObst) = A;      


end