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

end