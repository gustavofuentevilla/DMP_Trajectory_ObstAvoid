function [U, U_smooth, D_min] = getPotentialField(Omega, Obs, pot_par, Opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% getPotentialField computes a 2D potential field over a discretized spatial
% domain Omega based on closed (possibly non-convex) polygonal obstacles.
% The smoothed field U_smooth preserves the exact obstacle geometry at the 
% top plateau (U_i = pot_par.A(i)) and decays smoothly to zero strictly 
% outside the obstacle boundary over the radius pot_par.r(i).
%
% Inputs:
%   Omega   : (M x 2) matrix containing the [x_1, x_2] spatial coordinates 
%             of the discretized domain.
%   Obs     : (1 x N) or (N x 1) cell array, where each cell Obs{i} is a 
%             (P_i x 2) matrix of [x_1, x_2] vertices defining the closed 
%             boundary of the i-th obstacle.
%   pot_par : Structure containing the potential field parameters:
%               - pot_par.A : (1 x N) vector of potential amplitudes inside 
%                             each obstacle.
%               - pot_par.r : (1 x N) vector of exterior decay radii.
%
% Optional Name-Value Arguments (Opts):
%   decay   : (1 x 1) string or char specifying the exterior decay profile.
%             Valid options: "polynomial" (default) | "gaussian".
%               - "polynomial" : A_i * max(0, 1 - d/r_i)^p
%               - "gaussian"   : A_i * exp(-d^2 / (2 * sigma^2)), 3*sigma = r_i
%   p       : (1 x 1) positive scalar exponent for the "polynomial" decay 
%             profile (default: 3). Ignored when decay is "gaussian".
%
% Outputs:
%   U        : (M x 1) discontinuous raw potential field.
%                      (sum of individual obstacle potentials).
%   U_smooth : (M x 1) distance-based smoothed potential field.
%   D_min    : (M x 1) sum of unsigned Euclidean distances to all obstacles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

arguments
    Omega (:, 2) double
    Obs (1, :) cell
    pot_par (1, 1) struct
    Opts.decay (1, 1) string {mustBeMember(Opts.decay,...
                              ["polynomial", "gaussian"])} = "polynomial"
    Opts.p (1, 1) double {mustBePositive} = 3
end

num_pts = size(Omega, 1);
num_obs = numel(Obs);

U_i = zeros(num_pts, num_obs);
U_smooth_i = zeros(num_pts, num_obs);
D_i = zeros(num_pts, num_obs);

for i = 1:num_obs
    poly = Obs{i};
    
    % Identify interior and boundary points
    in_obs = inpolygon(Omega(:, 1), Omega(:, 2), poly(:, 1), poly(:, 2));
    U_i(:, i) = double(in_obs) * pot_par.A(i);
    
    % If radius is non-positive, keep discontinuous potential
    if pot_par.r(i) <= 0
        U_smooth_i(:, i) = U_i(:, i);
        continue;
    end
    
    % Compute exact Euclidean distance from all points in Omega to polygon i
    d_i = pointToPolygonDist(Omega, poly, in_obs);
    D_i(:,i) = d_i;
    
    % Apply selected radial decay profile outside the obstacle
    switch Opts.decay
        case "polynomial"
            u_norm = max(0, 1 - d_i / pot_par.r(i)).^Opts.p;
        case "gaussian"
            sigma = pot_par.r(i) / 3;
            u_norm = exp(-(d_i.^2) / (2 * sigma^2));
    end
    
    U_smooth_i(:, i) = pot_par.A(i) * u_norm;
end

% Sum individual contributions across obstacles
U = sum(U_i, 2);
U_smooth = sum(U_smooth_i, 2);
% D_sum = sum(D_i, 2);            % sum distance
D_min = min(D_i, [], 2);        % union distance

end