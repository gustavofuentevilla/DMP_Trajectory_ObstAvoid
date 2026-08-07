function C = isopotentialEllipse(X, obstacles)
% =========================================================================
% Inputs:
%   X           : k Positions to evaluate (k x 2)
%   obstacules  : n Obstacules description structure
%       pos     : position of obstacles (n x 2)
%       r       : semi-axis radius of elliptical obstacles (n x 2)
%       alpha   : rotation angle of ellipsoids (n x 1)
%
% Outputs:
%   C           : Isopotential function evaluated at X (k x n)
%
% =========================================================================

% Transponer datos de obstáculos a vectores fila (1 x n)
pos_x = obstacles.pos(:, 1)';
pos_y = obstacles.pos(:, 2)';
r_1    = obstacles.r(:, 1)';
r_2    = obstacles.r(:, 2)';
cos_a = cos(obstacles.alpha)';
sin_a = sin(obstacles.alpha)';

% Diferencias entre puntos (k x 1) y obstáculos (1 x n) -> Matrices de (k x n)
dX_1 = X(:, 1) - pos_x;
dX_2 = X(:, 2) - pos_y;

% Coordenadas rotadas de dimensión (k x n)
tmp_1 =  dX_1 .* cos_a + dX_2 .* sin_a;
tmp_2 = -dX_1 .* sin_a + dX_2 .* cos_a;

% Matriz final de función isopotencial (k x n)
C = (tmp_1 ./ r_1).^2 + (tmp_2 ./ r_2).^2 - 1;


%% Con un ciclo FOR
%
% pos = obstacles.pos;
% r = obstacles.r;
% alpha = obstacles.alpha;
% 
% n = size(pos, 1);           % Number of obstacles
% k = size(X, 1);             % Number of points to evaluate
% C = zeros(k, n);            % Initialize output matrix
% 
% for i = 1:n
% 
%     tmp1 = sum( (X - pos(i,:)).*...
%                 [cos(alpha(i)), sin(alpha(i))] ,2 );
%     tmp2 = sum( (X - pos(i,:)).*...
%                 [-sin(alpha(i)), cos(alpha(i))] ,2 );
%     C(:,i) = sum( ([tmp1, tmp2]./r(i,:)).^2 , 2 ) - 1; 
% 
% end

end