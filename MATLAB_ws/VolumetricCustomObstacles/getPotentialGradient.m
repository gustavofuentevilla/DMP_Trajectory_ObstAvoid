function grad_U = getPotentialGradient(X, Obs, pot_par, Opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% getPotentialGradient computes the analytical 2D spatial gradient 
% [dU_s/dx_1, dU_s/dx_2] of the distance-based smoothed potential field 
% U_smooth at arbitrary query points X.
%
% Inputs:
%   X       : (M x 2) matrix of query point coordinates [x_1, x_2].
%   Obs     : (1 x N) or (N x 1) cell array, where each cell Obs{i} is a 
%             (P_i x 2) matrix of [x_1, x_2] vertices defining the closed 
%             boundary of the i-th obstacle.
%   pot_par : Structure containing the potential field parameters:
%               - pot_par.A : (1 x N) vector of potential amplitudes.
%               - pot_par.r : (1 x N) vector of exterior decay radii.
%
% Optional Name-Value Arguments (Opts):
%   decay   : (1 x 1) string or char specifying the exterior decay profile.
%             Valid options: "polynomial" (default) | "gaussian".
%   p       : (1 x 1) positive scalar exponent for the "polynomial" decay 
%             profile (default: 3). Ignored when decay is "gaussian".
%
% Output:
%   grad_U  : (M x 2) matrix containing the total analytical gradient 
%             [dU_s/dx_1, dU_s/dx_2] summed across all obstacles.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

arguments
    X (:, 2) double
    Obs (1, :) cell
    pot_par (1, 1) struct
    Opts.decay (1, 1) string {mustBeMember(Opts.decay, ...
                              ["polynomial", "gaussian"])} = "polynomial"
    Opts.p (1, 1) double {mustBePositive} = 3
end

num_pts = size(X, 1);
num_obs = numel(Obs);

grad_U = zeros(num_pts, 2);

for i = 1:num_obs
    r_i = pot_par.r(i);
    A_i = pot_par.A(i);

    % Skip if obstacle has no active smooth decay region
    if r_i <= 0 || A_i == 0
        continue;
    end

    poly = Obs{i};
    in_obs = inpolygon(X(:, 1), X(:, 2), poly(:, 1), poly(:, 2));

    % Exact distance and outward unit gradient vector grad(d_i)
    [d_i, grad_d] = pointToPolygonDist(X, poly, in_obs);

    % Radial derivative d(U_smooth_i)/d(d_i) evaluated strictly outside
    dU_dd = zeros(num_pts, 1);
    ext_mask = (~in_obs) & (d_i > 0);

    if any(ext_mask)
        d_ext = d_i(ext_mask);
        switch Opts.decay
            case "polynomial"
                active = d_ext < r_i;
                dU_dd_ext = zeros(size(d_ext));
                dU_dd_ext(active) = -(Opts.p * A_i / r_i) * ...
                    (1 - d_ext(active) / r_i).^(Opts.p - 1);
                dU_dd(ext_mask) = dU_dd_ext;

            case "gaussian"
                sigma = r_i / 3;
                dU_dd(ext_mask) = -(A_i / sigma^2) * d_ext .* ...
                    exp(-(d_ext.^2) / (2 * sigma^2));
        end
    end

    % Chain rule: grad(U_smooth_i) = (dU_i / dd_i) * grad(d_i)
    grad_U = grad_U + dU_dd .* grad_d;
end

end