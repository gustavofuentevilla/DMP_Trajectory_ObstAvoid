function [Obs_convex, parent_idx] = decomposeObstaclesConvex(Obs, Opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% decomposeObstaclesConvex decomposes a cell array of closed (possibly
% non-convex) 2D polygonal obstacles into a union of convex sub-polygons
% so that the exterior Euclidean distance to each individual piece is C^1
% differentiable everywhere outside the piece (eliminating medial-axis
% gradient discontinuities in concave regions for SQP / fmincon).
%
% Each non-convex obstacle is converted to a MATLAB polyshape, triangulated
% via constrained Delaunay triangulation (triangulation(polyshape)), and
% optionally simplified by greedily merging adjacent convex pieces whenever
% their union remains strictly convex (Hertel-Mehlhorn heuristic).
%
% Inputs:
%   Obs        : (1 x N) cell array of polygonal obstacles, where Obs{i} is
%                a (P_i x 2) matrix of [x_1, x_2] boundary vertices.
%
% Optional Name-Value Arguments (Opts):
%   merge      : (1 x 1) logical (default: true).
%                If true, greedily merges adjacent triangles into larger
%                convex polygons to reduce the total number of constraints.
%                If false, returns the raw convex triangles.
%   tol        : (1 x 1) positive scalar geometric tolerance for convexity
%                and area checks (default: 1e-10).
%
% Outputs:
%   Obs_convex : (1 x M) cell array of convex sub-polygons (Q_m x 2) in
%                counter-clockwise vertex order, with M >= N.
%   parent_idx : (1 x M) integer row vector mapping each convex piece m
%                back to its parent obstacle index i in Obs.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

arguments
    Obs (1, :) cell
    Opts.merge (1, 1) logical = true
    Opts.tol (1, 1) double {mustBePositive} = 1e-10
end

Obs_convex = {};
parent_idx = [];

if isempty(Obs)
    return;
end

% Temporarily suppress polyshape auto-repair warnings and restore on exit
warn_state = warning("off", "MATLAB:polyshape:repairedBySimplify");
cleanup_obj = onCleanup(@() warning(warn_state));

num_obs = numel(Obs);

for i = 1:num_obs
    poly = Obs{i};
    if size(poly, 1) < 3
        continue;
    end

    ps = polyshape(poly(:, 1), poly(:, 2), "KeepCollinearPoints", false);
    ps_area = area(ps);
    if ps_area <= Opts.tol
        continue;
    end

    % Keep single-region, hole-free polygons as-is if already convex
    if ps.NumRegions == 1 && ps.NumHoles == 0
        ch = convhull(ps);
        if abs(area(ch) - ps_area) <= Opts.tol * max(1.0, area(ch))
            v_ccw = ensureCCW(ps.Vertices);
            Obs_convex{end + 1} = v_ccw; %#ok<AGROW>
            parent_idx(end + 1) = i; %#ok<AGROW>
            continue;
        end
    end

    % Constrained triangulation of the (possibly non-convex) polyshape
    tri = triangulation(ps);
    T = tri.ConnectivityList;
    V = tri.Points;

    if isempty(T)
        continue;
    end

    % Initialize list of convex polygons as CCW vertex-index row vectors
    n_tri = size(T, 1);
    pieces = cell(1, n_tri);
    valid = false(1, n_tri);
    for t_idx = 1:n_tri
        idx_vec = T(t_idx, :);
        pts = V(idx_vec, :);
        if signedArea2(pts) < 0
            idx_vec = fliplr(idx_vec);
            pts = V(idx_vec, :);
        end
        if 0.5 * abs(signedArea2(pts)) > Opts.tol
            pieces{t_idx} = idx_vec;
            valid(t_idx) = true;
        end
    end
    pieces = pieces(valid);

    % Optional Hertel-Mehlhorn greedy merging of adjacent convex pieces
    if Opts.merge && numel(pieces) > 1
        pieces = mergeConvexPieces(pieces, V, Opts.tol);
    end

    % Append resulting convex sub-polygons
    for m = 1:numel(pieces)
        v_piece = removeCollinearVertices(V(pieces{m}, :), Opts.tol);
        if size(v_piece, 1) >= 3
            Obs_convex{end + 1} = ensureCCW(v_piece); %#ok<AGROW>
            parent_idx(end + 1) = i; %#ok<AGROW>
        end
    end
end

end

%% ========================================================================
% Local Helper Functions
% =========================================================================

function pieces = mergeConvexPieces(pieces, V, tol)
% Greedily merges pairs of CCW convex polygons sharing a directed edge
% (u -> v in A, v -> u in B) whenever the resulting polygon is convex.

merged_any = true;
while merged_any && numel(pieces) > 1
    merged_any = false;
    n_p = numel(pieces);

    for a = 1:(n_p - 1)
        polyA = pieces{a};
        lenA = numel(polyA);

        for b = (a + 1):n_p
            polyB = pieces{b};
            lenB = numel(polyB);

            % Search for a shared opposing edge: (u -> v) in A, (v -> u) in B
            found_edge = false;
            idxA = 0;
            idxB = 0;

            for ea = 1:lenA
                u = polyA(ea);
                v = polyA(mod(ea, lenA) + 1);

                for eb = 1:lenB
                    if polyB(eb) == v && polyB(mod(eb, lenB) + 1) == u
                        found_edge = true;
                        idxA = ea;
                        idxB = eb;
                        break;
                    end
                end
                if found_edge
                    break;
                end
            end

            if ~found_edge
                continue;
            end

            % Splice polygons A and B along the removed shared edge (u, v):
            % A rotated to start at v: [v, a_next, ..., a_prev, u]
            % B rotated to start at u: [u, b_next, ..., b_prev, v]
            nextA = mod(idxA, lenA) + 1;
            nextB = mod(idxB, lenB) + 1;

            rotA = [polyA(nextA:end), polyA(1:(nextA - 1))];
            rotB = [polyB(nextB:end), polyB(1:(nextB - 1))];

            % Merged CCW loop drops duplicated endpoints u and v
            cand = [rotA(1:(end - 1)), rotB(1:(end - 1))];

            % Reject if polygons shared additional vertices (non-simple loop)
            if numel(unique(cand)) ~= numel(cand)
                continue;
            end

            % Accept merge if resulting polygon is convex (all CCW turns >= 0)
            if isConvexCCW(V(cand, :), tol)
                pieces{a} = cand;
                pieces(b) = [];
                merged_any = true;
                break;
            end
        end

        if merged_any
            break;
        end
    end
end

end

function tf = isConvexCCW(pts, tol)
% Returns true if vertex sequence pts (K x 2) is a convex CCW polygon.
K = size(pts, 1);
if K < 3
    tf = false;
    return;
end

p_prev = [pts(end, :); pts(1:(end - 1), :)];
p_next = [pts(2:end, :); pts(1, :)];

e1 = pts - p_prev;
e2 = p_next - pts;
cross_z = e1(:, 1) .* e2(:, 2) - e1(:, 2) .* e2(:, 1);

scale = max(vecnorm(e1, 2, 2) .* vecnorm(e2, 2, 2), 1e-16);
tf = all(cross_z >= -tol * scale) && (signedArea2(pts) > tol);
end

function pts_clean = removeCollinearVertices(pts, tol)
% Removes redundant vertices lying on the straight segment between neighbors.
K = size(pts, 1);
if K <= 3
    pts_clean = pts;
    return;
end

keep = true(K, 1);
for k = 1:K
    k_prev = mod(k - 2, K) + 1;
    k_next = mod(k, K) + 1;
    e1 = pts(k, :) - pts(k_prev, :);
    e2 = pts(k_next, :) - pts(k, :);
    cross_z = abs(e1(1) * e2(2) - e1(2) * e2(1));
    denom = max(norm(e1) * norm(e2), 1e-16);
    if cross_z <= tol * denom && dot(e1, e2) > 0
        keep(k) = false;
    end
end

if sum(keep) >= 3
    pts_clean = pts(keep, :);
else
    pts_clean = pts;
end
end

function pts_ccw = ensureCCW(pts)
% Ensures counter-clockwise vertex ordering for a 2D polygon.
if signedArea2(pts) < 0
    pts_ccw = flipud(pts);
else
    pts_ccw = pts;
end
end

function area2 = signedArea2(pts)
% Computes twice the signed area (positive for CCW, negative for CW).
x = pts(:, 1);
y = pts(:, 2);
x_next = [x(2:end); x(1)];
y_next = [y(2:end); y(1)];
area2 = sum(x .* y_next - x_next .* y);
end
