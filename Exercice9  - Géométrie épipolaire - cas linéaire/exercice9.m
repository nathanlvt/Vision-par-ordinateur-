%%% Exerccie 9 - Géométrie épipolaire - cas linéaire

clc; clear; close all;
addpath("GroundTruth\");
addpath("RealData\");
addpath("..\function\");

%% Q1 - Calculer la matrice fondamentale F avec la décomposition SVD et vérifier
% Charger les données des fichiers
pts1 = load('2dpts_1.txt'); % Points dans l'image gauche (u, v)
pts2 = load('2dpts_2.txt'); % Points dans l'image droite (u', v')
A1 = load('A1.txt'); % Paramètres intrinsèques de la caméra 1
A2 = load('A2.txt'); % Paramètres intrinsèques de la caméra 2
R12 = load('R12.txt'); % Rotation entre les deux caméras
t12 = load('t12.txt'); % Translation entre les deux caméras

% Homogénéiser les points 2D
pts1_hom = [pts1, ones(size(pts1, 1), 1)];
pts2_hom = [pts2, ones(size(pts2, 1), 1)];

%% Étape 1 : Construction de la matrice A (algorithme des 8 points)
N = size(pts1, 1); % Nombre de correspondances
A = zeros(N, 9); % Initialisation de la matrice A
for i = 1:N
    x1 = pts1_hom(i, 1); y1 = pts1_hom(i, 2);
    x2 = pts2_hom(i, 1); y2 = pts2_hom(i, 2);
    A(i, :) = [x2 * x1, x2 * y1, x2, y2 * x1, y2 * y1, y2, x1, y1, 1];
end

% Appliquer la décomposition SVD pour trouver F
[~, ~, V] = svd(A);
F = reshape(V(:, end), 3, 3)';

% Enforcer la contrainte de rang 2 sur F
[U, S, V] = svd(F);
S(3, 3) = 0; % Forcer le dernier singulier à 0
F = U * S * V';

% Normaliser F pour une comparaison cohérente
F = F / norm(F, 'fro');
F = F * sign(F(1, 1));

disp('Matrice fondamentale calculée (F) :');
disp(F);

% Étape 2 : Calculer la matrice fondamentale théorique (F_gt)
% Construire la matrice essentielle E
t12 = t12 / norm(t12); % Normalisation de t12
t_cross = [0, -t12(3), t12(2); t12(3), 0, -t12(1); -t12(2), t12(1), 0]; % [t]_x
E = t_cross * R12; % Matrice essentielle

% Calculer F_gt à partir de E
F_gt = inv(A2)' * E * inv(A1);

% Normaliser F_gt pour la comparaison
F_gt = F_gt / norm(F_gt, 'fro');
F_gt = F_gt * sign(F_gt(1, 1));

disp('Matrice fondamentale GroundTruth normalisée (F_gt) :');
disp(F_gt);

% Étape 3 : Calculer la différence entre F et F_gt
diff_F = norm(F - F_gt, 'fro'); % Norme de Frobenius pour la différence
disp('Erreur entre F estimée et F ground truth (norme Frobenius) :');
disp(diff_F);

%% Q2
% Calcul de l'épipole e1 dans l'image 1 (noyau de F)
[U1, ~, ~] = svd(F); % Décomposition SVD de F
e1 = U1(:, end); % Le dernier vecteur singulier de F correspond à l'épipole e1

% Calcul de l'épipole e2 dans l'image 2 (noyau de F^T)
[U2, ~, ~] = svd(F'); % Décomposition SVD de F transposé
e2 = U2(:, end); % Le dernier vecteur singulier de F^T correspond à l'épipole e2

% Normaliser les épipoles pour obtenir les coordonnées homogènes
e1 = e1 / e1(3); % Normalisation de e1
e2 = e2 / e2(3); % Normalisation de e2
disp('Épipole dans limage 1 (e1) :');
disp(e1);
disp('Épipole dans limage 2 (e2) :');
disp(e2);

%% Q3
N = size(pts1, 1);

% Calcul de l'erreur épipolaire moyenne dans l'image 2
epipolar_error_2 = 0;

for i = 1:N
    % Récupérer le point dans l'image 1 (homogène)
    x1 = pts1_hom(i, :)';
    
    % Calculer la droite épipolaire correspondante dans l'image 2
    l2 = F * x1; % La droite épipolaire dans l'image 2
    
    % Récupérer le point dans l'image 2
    x2 = pts2_hom(i, :)';
    
    % Calculer la distance entre le point x2 et la droite l2
    distance = abs(l2' * x2) / sqrt(l2(1)^2 + l2(2)^2);
    epipolar_error_2 = epipolar_error_2 + distance;
end

% Calcul de l'erreur épipolaire moyenne sur l'image 2
mean_epipolar_error_2 = epipolar_error_2 / N;

% Calcul de l'erreur épipolaire moyenne dans l'image 1
epipolar_error_1 = 0;

for i = 1:N
    % Récupérer le point dans l'image 2 (homogène)
    x2 = pts2_hom(i, :)';
    
    % Calculer la droite épipolaire correspondante dans l'image 1
    l1 = F' * x2; % 
    
    % Récupérer le point dans l'image 1
    x1 = pts1_hom(i, :)';
    
    % Calculer la distance entre le point x1 et la droite l1
    distance = abs(l1' * x1) / sqrt(l1(1)^2 + l1(2)^2);
    epipolar_error_1 = epipolar_error_1 + distance;
end

% Calcul de l'erreur épipolaire moyenne sur l'image 1
mean_epipolar_error_1 = epipolar_error_1 / N;

% Afficher les résultats
disp("Erreur épipolaire moyenne dans l'image 2 :");
disp(mean_epipolar_error_2);
disp("Erreur épipolaire moyenne dans l'image 1 :");
disp(mean_epipolar_error_1);

%% Q4
disp("Rang de F:");
disp(rank(F));

%% Q5 - Ajouter du bruit gaussien et recalculer F
% Définir les niveaux de bruit
sigma_values = [0.5, 1]; % Sigma = 0.5 pixels, puis sigma = 1 pixel

for sigma = sigma_values
    % Ajouter du bruit gaussien aux coordonnées des points
    pts1_noisy = pts1 + sigma * randn(size(pts1)); % Bruit sur pts1
    pts2_noisy = pts2 + sigma * randn(size(pts2)); % Bruit sur pts2

    % Homogénéiser les points bruités
    pts1_hom_noisy = [pts1_noisy, ones(size(pts1_noisy, 1), 1)];
    pts2_hom_noisy = [pts2_noisy, ones(size(pts2_noisy, 1), 1)];

    % Recalculer la matrice fondamentale à partir des points bruités
    % Construire la matrice A pour la méthode des 8 points
    A_noisy = zeros(N, 9);
    for i = 1:N
        x1 = pts1_hom_noisy(i, 1); y1 = pts1_hom_noisy(i, 2);
        x2 = pts2_hom_noisy(i, 1); y2 = pts2_hom_noisy(i, 2);
        A_noisy(i, :) = [x2 * x1, x2 * y1, x2, y2 * x1, y2 * y1, y2, x1, y1, 1];
    end

    % Appliquer la SVD pour calculer F bruitée
    [~, ~, V_noisy] = svd(A_noisy);
    F_noisy = reshape(V_noisy(:, end), 3, 3)';

    % Normaliser F bruitée
    F_noisy = F_noisy / norm(F_noisy, 'fro');
    F_noisy = F_noisy * sign(F_noisy(1, 1));

    % Calculer l'erreur épipolaire moyenne pour les points bruités
    epipolar_error_2_noisy = 0;
    for i = 1:N
        x1_noisy = pts1_hom_noisy(i, :)';
        l2_noisy = F_noisy * x1_noisy; % Droite épipolaire dans l'image 2
        x2_noisy = pts2_hom_noisy(i, :)';
        distance_noisy = abs(l2_noisy' * x2_noisy) / sqrt(l2_noisy(1)^2 + l2_noisy(2)^2);
        epipolar_error_2_noisy = epipolar_error_2_noisy + distance_noisy;
    end
    mean_epipolar_error_2_noisy = epipolar_error_2_noisy / N;

    epipolar_error_1_noisy = 0;
    for i = 1:N
        x2_noisy = pts2_hom_noisy(i, :)';
        l1_noisy = F_noisy' * x2_noisy; % Droite épipolaire dans l'image 1
        x1_noisy = pts1_hom_noisy(i, :)';
        distance_noisy = abs(l1_noisy' * x1_noisy) / sqrt(l1_noisy(1)^2 + l1_noisy(2)^2);
        epipolar_error_1_noisy = epipolar_error_1_noisy + distance_noisy;
    end
    mean_epipolar_error_1_noisy = epipolar_error_1_noisy / N;

    % Afficher les résultats pour chaque niveau de bruit
    disp(['Sigma = ', num2str(sigma), ' pixels']);
    disp('Matrice fondamentale recalculée avec points bruités (F_noisy) :');
    disp(F_noisy);
    disp('Erreur épipolaire moyenne dans l''image 2 (bruitée) :');
    disp(mean_epipolar_error_2_noisy);
    disp('Erreur épipolaire moyenne dans l''image 1 (bruitée) :');
    disp(mean_epipolar_error_1_noisy);
end

%%%
% On observe que les erreur épipolaire moyenne sont de mêmes ordres de
% grandeur que la valeur sigma.

%% Q6 - Visualisation des épipolaires

% Charger les données des fichiers
pts1 = load('pts1.txt'); % Points dans l'image gauche
pts2 = load('pts2.txt'); % Points dans l'image droite

% Charger les images
img1 = imread('castle.01.jpg'); % Image gauche
img2 = imread('castle.02.jpg'); % Image droite

% Homogénéiser les points 2D
pts1_hom = [pts1, ones(size(pts1, 1), 1)];
pts2_hom = [pts2, ones(size(pts2, 1), 1)];

% Calculer la matrice fondamentale F (algorithme des 8 points)
N = size(pts1, 1);
A = zeros(N, 9);
for i = 1:N
    x1 = pts1_hom(i, 1); y1 = pts1_hom(i, 2);
    x2 = pts2_hom(i, 1); y2 = pts2_hom(i, 2);
    A(i, :) = [x2 * x1, x2 * y1, x2, y2 * x1, y2 * y1, y2, x1, y1, 1];
end

[~, ~, V] = svd(A);
F = reshape(V(:, end), 3, 3)';

[U, S, V] = svd(F);
S(3, 3) = 0; % Forcer le rang à 2
F = U * S * V';
F = F / norm(F, 'fro');

% Visualiser les droites épipolaires dans l'image 2 pour chaque point dans l'image 1
figure;
imshow(img2); hold on;
title('Épipolaires dans l''image 2 (droites générées par les points de l''image 1)');

for i = 1:size(pts1, 1)
    % Point dans l'image 1
    x1 = pts1_hom(i, :)';

    % Droite épipolaire correspondante dans l'image 2
    l2 = F * x1;

    % Paramètres de la droite ax + by + c = 0
    a = l2(1); b = l2(2); c = l2(3);

    % Trouver les points d'intersection de la droite avec les bords de l'image
    [rows, cols, ~] = size(img2);
    x = [1, cols]; % Bord gauche et droit de l'image
    y = (-a * x - c) / b; % Calculer y pour x

    % Garder les points qui sont dans les limites de l'image
    valid_idx = (y >= 1) & (y <= rows);
    x = x(valid_idx);
    y = y(valid_idx);

    % Dessiner la droite
    if numel(x) == 2
        plot(x, y, 'r', 'LineWidth', 1);
    end
end

% Visualiser les points correspondants
plot(pts2(:, 1), pts2(:, 2), 'bo', 'MarkerSize', 5);

% Visualiser les droites épipolaires dans l'image 1 pour chaque point dans l'image 2
figure;
imshow(img1); hold on;
title('Épipolaires dans l''image 1 (droites générées par les points de l''image 2)');

for i = 1:size(pts2, 1)
    % Point dans l'image 2
    x2 = pts2_hom(i, :)';

    % Droite épipolaire correspondante dans l'image 1
    l1 = F' * x2;

    % Paramètres de la droite ax + by + c = 0
    a = l1(1); b = l1(2); c = l1(3);

    % Trouver les points d'intersection de la droite avec les bords de l'image
    [rows, cols, ~] = size(img1);
    x = [1, cols]; % Bord gauche et droit de l'image
    y = (-a * x - c) / b; % Calculer y pour x

    % Garder les points qui sont dans les limites de l'image
    valid_idx = (y >= 1) & (y <= rows);
    x = x(valid_idx);
    y = y(valid_idx);

    % Dessiner la droite
    if numel(x) == 2
        plot(x, y, 'r', 'LineWidth', 1);
    end
end

% Visualiser les points correspondants
plot(pts1(:, 1), pts1(:, 2), 'bo', 'MarkerSize', 5);

