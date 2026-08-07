function Ellipse = computeEllipse(parameters)

% 1. Parámetros de entrada
r = parameters.r;               % [r_1, r_2] Semiejes mayor y menor
X0 = parameters.pos;            % [x0, y0] Centro de la elipse
alpha = parameters.alpha;       % Ángulo de rotación

% 2. Generar el parámetro angular
t = linspace(0, 2*pi, 100).'; 

% 3. Elipse canónica en forma matricial (N x 2)
% Cada fila es un punto [x_canónico, y_canónico]
Canonico = [r(1) * cos(t), r(2) * sin(t)];

% 4. Matriz de rotación
R = [cos(alpha), -sin(alpha); ...
     sin(alpha),  cos(alpha)];

% 5. Transformación lineal y traslación vectorizada
Ellipse = Canonico * R.' + X0;


end