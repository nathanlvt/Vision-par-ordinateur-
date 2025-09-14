%%% Exercice0 - Projection 3D-2D
%%
% Load
points3D = load('3dpts.txt'); 
projection_matrix = load('proj_mat1.txt');

points3D_homogeneous = [points3D, ones(size(points3D, 1), 1)];
points2D_homogeneous = projection_matrix * points3D_homogeneous';

% Normalisation
points2D = points2D_homogeneous ./ points2D_homogeneous(3, :);
points2D = points2D(1:2, :)';

%%
% Visualiser les points projetés
figure(1);
plot(points2D(:, 1), points2D(:, 2), 'bo');
title('Projection des points 3D sur le plan 2D');
xlabel('x (pixels)');
ylabel('y (pixels)');
grid on;



