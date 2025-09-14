%%% Exercice 3 - Reconstruction 3D


%%
points2D_1 = load('2dpts_1.txt');
points2D_2 = load('2dpts_2.txt');
points3D = load('3dpts.txt');

% Charger les points 2D des images de la scène
points2D_cam1 = load('2dpts-scene_1.txt'); % Nx2
points2D_cam2 = load('2dpts-scene_2.txt'); % Nx2


points2D = [points2D_1 points2D_2];
%% Q1
B1 = [];
B2 = [];
for i = 1:size(point3D, 1)



    B1 = [B1;
         points3D(i, :) 1 0 0 0 0 -points2D(i, 1)*points3D(i, :) -points2D(i, 1) ;
         0 0 0 0 points3D(i, :) 1 -points2D(i, 2)*points3D(i, :) -points2D(i, 2)];
    B2 = [B2;
         points3D(i, :) 1 0 0 0 0 -points2D(i, 3)*points3D(i, :) -points2D(i, 3) ;
         0 0 0 0 points3D(i, :) 1 -points2D(i, 4)*points3D(i, :) -points2D(i, 4)];

end

[U1 D1 V1] = svd(B1);
m1 = V1(:, end); % solution de l'équation 
m1 = reshape(m1, [4,3])';

lambda1 = norm(m1(end, 1:3));
m1 = m1 / lambda1;

[U2 D2 V2] = svd(B2);
m2 = V2(:, end); % solution de l'équation 
m2 = reshape(m2, [4,3])';

lambda2 = norm(m2(end, 1:3));
m2 = m2 / lambda2;

%% Q2

% Initialiser les variables
num_points = size(points2D_cam1, 1);
points3D_scene = zeros(num_points, 3);

for i = 1:num_points
    % Extraire les coordonnées des points 2D pour chaque caméra
    u1 = points2D_cam1(i, 1);
    v1 = points2D_cam1(i, 2);
    u2 = points2D_cam2(i, 1);
    v2 = points2D_cam2(i, 2);

    % Construire la matrice A pour résoudre A * X = 0
    A = [u1 * m1(3,:) - m1(1,:);
         v1 * m1(3,:) - m1(2,:);
         u2 * m2(3,:) - m2(1,:);
         v2 * m2(3,:) - m2(2,:)];

    % Résoudre avec la SVD
    [~, ~, V] = svd(A);
    X = V(:, end);
    X = X / X(4); % Normaliser pour obtenir la coordonnée homogène

    % Stocker les coordonnées 3D
    points3D_scene(i, :) = X(1:3);
end

%%
% Visualiser les points 3D reconstruits
% Visualiser les points 3D reconstruits avec quelques améliorations esthétiques
% Visualiser les points 3D reconstruits avec des points plus petits
figure;
scatter3(points3D_scene(:, 1), points3D_scene(:, 2), points3D_scene(:, 3), 20, 'b', 'filled'); % Taille des points réduite à 20
title('Reconstruction de la Scène 3D');
xlabel('X');
ylabel('Y');
zlabel('Z');
grid on;
axis equal;
view(-30, 20); % Ajuster légèrement la vue pour une meilleure perspective

%% Q3)

% Décomposition des matrices pour obtenir K, R, t
[K1, R1, t1] = decomposeProjectionMatrix(m1);
[K2, R2, t2] = decomposeProjectionMatrix(m2);

% Calculer la rotation relative et la translation
R_relative = R2 * R1';
t_relative = t2 - R_relative * t1;

% Afficher les résultats
disp('Rotation relative :');
disp(R_relative);
disp('Translation relative :');
disp(t_relative);



