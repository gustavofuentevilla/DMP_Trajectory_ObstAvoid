function [f_obst, steer_dir] = getObstacleForce(y, y_dot, Obs, pot_par, steer_dir, Opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% getObstacleForce computes the total 2D obstacle avoidance force for a DMP
% combining:
%   1) Normal repulsion from the distance-based smoothed potential field.
%   2) Tangential (vortex) sliding component to escape concave local minima.
%   3) Velocity-dependent circulation sign (latched per obstacle while
%      inside its influence zone) and approach-angle modulation.
%
% Inputs:
%   y         : (1 x 2) current DMP position [x_1, x_2].
%   y_dot     : (1 x 2) current DMP velocity [v_1, v_2].
%   Obs       : (1 x N) cell array of polygonal obstacle vertices (P_i x 2).
%   pot_par   : Structure with fields .A (amplitudes) and .r (decay radii).
%   steer_dir : (1 x N) vector storing latched steering signs (+1 CCW, -1 CW,
%               0 inactive) for each obstacle across integration steps.
%
% Optional Name-Value Arguments (Opts):
%   decay     : "polynomial" (default) | "gaussian".
%   p         : Positive exponent for "polynomial" decay (default: 3).
%   gamma_t   : Non-negative tangential sliding gain (default: 1.5).
%               Set gamma_t = 0 for pure normal repulsion.
%   w0        : Minimum velocity-modulation factor in [0, 1] when moving
%               tangentially or away from the obstacle (default: 0.4).
%               Set w0 = 1 to disable velocity modulation.
%
% Outputs:
%   f_obst    : (1 x 2) total obstacle avoidance perturbation force.
%   steer_dir : (1 x N) updated steering sign vector.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

arguments
    y (1, 2) double
    y_dot (1, 2) double
    Obs (1, :) cell
    pot_par (1, 1) struct
    steer_dir (1, :) double
    Opts.decay (1, 1) string {mustBeMember(Opts.decay, ...
                              ["polynomial", "gaussian"])} = "polynomial"
    Opts.p (1, 1) double {mustBePositive} = 3
    Opts.gamma_t (1, 1) double {mustBeNonnegative} = 1.5
    Opts.w0 (1, 1) double {mustBeInRange(Opts.w0, 0, 1)} = 0.4
end

num_obs = numel(Obs);
f_obst = [0, 0];
v_norm = norm(y_dot);

for i = 1:num_obs
    r_i = pot_par.r(i);
    A_i = pot_par.A(i);

    if r_i <= 0 || A_i == 0
        steer_dir(i) = 0;
        continue;
    end

    poly = Obs{i};
    in_obs = inpolygon(y(1), y(2), poly(:, 1), poly(:, 2));
    [d_i, n_vec] = pointToPolygonDist(y, poly, in_obs);

    % Determine active influence zone
    switch Opts.decay
        case "polynomial"
            in_zone = (~in_obs) && (d_i > 0) && (d_i < r_i);
        case "gaussian"
            in_zone = (~in_obs) && (d_i > 0) && (d_i < 1.5 * r_i);
    end

    % Reset latched steering direction once strictly outside influence zone
    if ~in_zone
        if ~in_obs
            steer_dir(i) = 0;
        end
        continue;
    end

    % Magnitude of radial derivative g_i = -dU_i / dd_i >= 0
    switch Opts.decay
        case "polynomial"
            g_i = (Opts.p * A_i / r_i) * (1 - d_i / r_i)^(Opts.p - 1);
        case "gaussian"
            sigma = r_i / 3;
            g_i = (A_i / sigma^2) * d_i * exp(-(d_i^2) / (2 * sigma^2));
    end

    % Latch circulation direction (+1 CCW, -1 CW) upon entering zone
    if steer_dir(i) == 0
        centroid = mean(poly, 1);
        r_c = y - centroid;
        cross_val = r_c(1) * y_dot(2) - r_c(2) * y_dot(1);
        tol = 1e-4 * norm(r_c) * max(v_norm, 1e-6);

        if abs(cross_val) > tol
            steer_dir(i) = sign(cross_val);
        else
            steer_dir(i) = 1; % Default CCW tie-breaker for head-on approach
        end
    end

    % Unit tangent vector (90 deg CCW from outward normal)
    t_vec = [-n_vec(2), n_vec(1)];

    % Approach-velocity modulation factor
    if v_norm > 1e-8
        cos_theta = dot(y_dot, n_vec) / v_norm;
        w_vel = Opts.w0 + (1 - Opts.w0) * max(0, -cos_theta);
    else
        w_vel = 1.0;
    end

    % Normal repulsion + tangential vortex sliding
    f_obst = f_obst + w_vel * g_i * (n_vec + Opts.gamma_t * steer_dir(i) * t_vec);
end

end