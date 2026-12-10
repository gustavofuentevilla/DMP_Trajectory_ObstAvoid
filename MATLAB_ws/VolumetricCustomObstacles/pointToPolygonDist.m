function [d, grad_d] = pointToPolygonDist(Omega, poly, in_obs, Opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% pointToPolygonDist computes the exact Euclidean distance from every 2D
% query point in Omega to a closed polygon boundary in a fully vectorized
% manner, and optionally returns the outward unit gradient vector grad(d).
%
% Inputs:
%   Omega  : (M x 2) matrix of query point coordinates [x_1, x_2].
%   poly   : (P x 2) matrix of polygon boundary vertices [x_1, x_2].
%   in_obs : (M x 1) logical vector indicating points inside/on the polygon.
%
% Optional Name-Value Arguments (Opts):
%   signed : (1 x 1) logical (default: false).
%            - false : unsigned distance (0 inside/on boundary), grad_d = 0
%                      inside/on boundary.
%            - true  : signed distance (< 0 strictly inside, > 0 outside),
%                      with grad_d always pointing outward (increasing d).
%
% Outputs:
%   d      : (M x 1) column vector of Euclidean distances to the boundary.
%   grad_d : (M x 2) matrix of outward unit gradient vectors.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

arguments
    Omega (:, 2) double
    poly (:, 2) double
    in_obs (:, 1) logical
    Opts.signed (1, 1) logical = false
end

% Polygon edges defined from vertex p1 to consecutive vertex p2 (closed loop)
p1 = poly;
p2 = [poly(2:end, :); poly(1, :)];
edge = p2 - p1;

% Squared length of each edge (protect against repeated consecutive vertices)
edge_len_sq = sum(edge.^2, 2);
edge_len_sq(edge_len_sq == 0) = eps;

% Vectorized projection of all M points onto all P edges (M x P matrices)
dx = Omega(:, 1) - p1(:, 1)';
dy = Omega(:, 2) - p1(:, 2)';
ex = edge(:, 1)';
ey = edge(:, 2)';

% Normalized projection parameter clamped to segment bounds [0, 1]
t = (dx .* ex + dy .* ey) ./ edge_len_sq';
t = max(0, min(1, t));

% Vectors from closest point on each edge to each query point (M x P)
vx = dx - t .* ex;
vy = dy - t .* ey;

% Minimum squared Euclidean distance and index of closest edge
dist_sq = vx.^2 + vy.^2;
[min_dist_sq, idx_min] = min(dist_sq, [], 2);
d_raw = sqrt(min_dist_sq);

d = d_raw;
if Opts.signed
    d(in_obs) = -d_raw(in_obs);
else
    d(in_obs) = 0;
end

% Compute outward unit gradient vector only if requested
if nargout > 1
    num_pts = size(Omega, 1);
    grad_d = zeros(num_pts, 2);
    lin_idx = sub2ind(size(dist_sq), (1:num_pts)', idx_min);
    v_closest = [vx(lin_idx), vy(lin_idx)];

    ext_mask = (~in_obs) & (d_raw > 0);
    if any(ext_mask)
        grad_d(ext_mask, :) = v_closest(ext_mask, :) ./ d_raw(ext_mask);
    end

    if Opts.signed
        int_mask = in_obs & (d_raw > 0);
        if any(int_mask)
            grad_d(int_mask, :) = -v_closest(int_mask, :) ./ d_raw(int_mask);
        end
    end
end

end