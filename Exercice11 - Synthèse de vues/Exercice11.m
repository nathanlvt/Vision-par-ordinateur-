%%% Exercice 11 - Synthèse de vues : Question 1

clc; clear; close all;

% Chargement des données
pts1 = load('2Dpts_1.txt'); % Points dans l'image 1
pts2 = load('2Dpts_2.txt'); % Points dans l'image 2
pts3 = load('2Dpts_3.txt'); % Points dans l'image 3 (vérité terrain)

%% Question 1

% Étape 1 : Normalisation et échantillonnage
% Sélectionner 50 points aléatoires
num_points = 50;
rand_indices = randperm(size(pts1, 1), num_points);
pts1_sample = pts1(rand_indices, :);
pts2_sample = pts2(rand_indices, :);
pts3_sample = pts3(rand_indices, :);

% Normalisation des points
[pts1_norm, T1] = normalize_points(pts1_sample);
[pts2_norm, T2] = normalize_points(pts2_sample);
[pts3_norm, T3] = normalize_points(pts3_sample);

% Étape 2 : Calcul des matrices fondamentales
% Calcul des matrices fondamentales normalisées
F13 = compute_fundamental_matrix(pts1_norm, pts3_norm);
F23 = compute_fundamental_matrix(pts2_norm, pts3_norm);

% Forcer le rang 2
F13 = enforce_rank2(F13);
F23 = enforce_rank2(F23);

% Dénormalisation des matrices fondamentales
F13 = T3' * F13 * T1;
F23 = T3' * F23 * T2;

disp('Matrice fondamentale F13 :');
disp(F13);

disp('Matrice fondamentale F23 :');
disp(F23);

% Étape 3 : Synthèse des points dans l'image 3
N = size(pts1, 1);
synth_pts3 = zeros(N, 2);

for i = 1:N
    % Point dans l'image 1 (homogène)
    x1 = [pts1(i, :) 1]';

    % Droite épipolaire dans l'image 3 générée par F13
    l3_from_1 = F13 * x1;

    % Point dans l'image 2 (homogène)
    x2 = [pts2(i, :) 1]';

    % Droite épipolaire dans l'image 3 générée par F23
    l3_from_2 = F23 * x2;

    % Intersection des deux droites épipolaires dans l'image 3
    intersection = intersect_epipolar_lines(l3_from_1, l3_from_2);

    % Sauvegarder les coordonnées synthétisées
    synth_pts3(i, :) = intersection(1:2)';
end

% Étape 4 : Calcul de l'erreur euclidienne moyenne
% Calculer les erreurs pour chaque point
errors = sqrt(sum((synth_pts3 - pts3).^2, 2));
mean_error = mean(errors);

disp('Erreur euclidienne moyenne (en pixels) :');
disp(mean_error);

%% Question 2

% Etape 1
% Charger les images
im1 = imread('castle.01.jpg');
im2 = imread('castle.02.jpg');
im3 = imread('castle.03.jpg');

% Charger les points de correspondance
load('pts2d.mat'); % Charge les variables pts1, pts2, pts3

pts1 = pts(:,:,1);
pts2 = pts(:,:,2);
pts3 = pts(:,:,3);

% Afficher la première image et les points
figure;
subplot(1,3,1); % Diviser en une rangée et trois colonnes
imshow(im1); % Afficher l'image
hold on;
plot(pts1(:, 1), pts1(:, 2), 'r+'); % Tracer les points
title('Image 1 avec points');

% Afficher la deuxième image et les points
subplot(1,3,2);
imshow(im2);
hold on;
plot(pts2(:, 1), pts2(:, 2), 'g+'); % Tracer les points
title('Image 2 avec points');

% Afficher la troisième image et les points
subplot(1,3,3);
imshow(im3);
hold on;
plot(pts3(:, 1), pts3(:, 2), 'b+'); % Tracer les points
title('Image 3 avec points');

%% Sélection aléatoire de 50 points
num_points = 50;
indices = randperm(size(pts1, 1), num_points);

pts1_sample = pts1(indices, :);
pts2_sample = pts2(indices, :);
pts3_sample = pts3(indices, :);

% Normalisation des points
[pts1_norm, T1] = normalize_points(pts1_sample);
[pts3_norm, T3] = normalize_points(pts3_sample);
[pts2_norm, T2] = normalize_points(pts2_sample);

% Calcul de F13
A13 = construct_matrix_A(pts1_norm, pts3_norm);
[~, ~, V] = svd(A13);
F13 = reshape(V(:, end), 3, 3)';
F13 = enforce_rank2(F13);

% Dénormalisation de F13
F13 = T3' * F13 * T1;

% Calcul de F23
A23 = construct_matrix_A(pts2_norm, pts3_norm);
[~, ~, V] = svd(A23);
F23 = reshape(V(:, end), 3, 3)';
F23 = enforce_rank2(F23);

% Dénormalisation de F23
F23 = T3' * F23 * T2;


%% Droites épipolaires et synthèse

figure;
imshow(im3); hold on;

% Droites épipolaires depuis F13 (points de l'image 1)
for i = 1:size(pts1, 1)
    l = F13 * [pts1(i, :), 1]'; % Calcul de la droite épipolaire
    x = 1:size(im3, 2); % Coordonnées x
    y = -(l(1) * x + l(3)) / l(2); % y = -(a*x + c)/b
    plot(x, y, 'r'); % Trace la droite épipolaire
end


% Droites épipolaires depuis F23 (points de l'image 2)
for i = 1:size(pts2, 1)
    l = F23 * [pts2(i, :), 1]'; % Calcul de la droite épipolaire
    x = 1:size(im3, 2); % Coordonnées x
    y = -(l(1) * x + l(3)) / l(2); % y = -(a*x + c)/b
    plot(x, y, 'g'); % Trace la droite épipolaire
end
legend('Droites épipolaires de F13 rouge', 'Droites épipolaires de F23 vert');
title('Droites épipolaires dans l''image 3');

% Synthèse des points
% Étape 3 : Synthèse des points dans l'image 3
synth_pts3_epipolar = synthesize_points(pts1, pts2, F13, F23);

% Affichage des points synthétisés sur l'image 3
figure;
imshow(im3); hold on;
plot(synth_pts3_epipolar(:, 1), synth_pts3_epipolar(:, 2),'g+');
hold on;

%% Question 3 

[pts1_norm_all, T1] = normalize_points(pts1);
[pts3_norm_all, T3] = normalize_points(pts3);
[pts2_norm_all, T2] = normalize_points(pts2);

% Calcul du tenseur trifocal avec points normalisés
T_norm = compute_trifocal_tensor(pts1_norm_all, pts2_norm_all, pts3_norm_all);

% Synthèse des points dans l'image 3 (normalisés)
synth_pts3_norm = synthesize_trifocal(pts1_norm, pts2_norm, T_norm);

% Dénormalisation des points synthétisés
synth_pts3_trifo = (T3 \ [synth_pts3_norm, ones(num_points, 1)]')';
synth_pts3_trifo = synth_pts3_trifo(:, 1:2) ./ synth_pts3_trifo(:, 3);

% % Synthèse des points dans l'image 3
% synth_pts3_trifo = synthesize_trifocal(pts1_sample, pts2_sample, T); % Pour avoir le bon nombre de point (50)

% Calcul des erreurs euclidiennes
% Erreur pour le tenseur trifocal
errors_trifocal = sqrt(sum((synth_pts3_trifo - pts3_sample).^2, 2));
mean_error_trifocal = mean(errors_trifocal);

% Erreur pour la géométrie épipolaire
synth_pts3_epipolar = synthesize_points(pts1_sample, pts2_sample, F13, F23); % Pour avoir le bon nombre de point (50)

errors_epipolar = sqrt(sum((synth_pts3_epipolar - pts3_sample).^2, 2));
mean_error_epipolar = mean(errors_epipolar);

disp(['Erreur euclidienne moyenne (Tenseur Trifocal) : ', num2str(mean_error_trifocal)]);
disp(['Erreur euclidienne moyenne (Géométrie Épipolaire) : ', num2str(mean_error_epipolar)]);

% Comparaison des résultats
if mean_error_trifocal < mean_error_epipolar
    disp('La méthode basée sur le tenseur trifocal donne de meilleurs résultats.');
else
    disp('La méthode basée sur la géométrie épipolaire donne de meilleurs résultats.');
end

% Visualisation des résultats
figure;
imshow('castle.03.jpg'); hold on;

% Points de vérité terrain
plot(pts3_sample(:, 1), pts3_sample(:, 2), 'go', 'DisplayName', 'Vérité terrain');

% Points synthétisés par le tenseur trifocal
plot(synth_pts3_trifo(:, 1), synth_pts3_trifo(:, 2), 'rx', 'DisplayName', 'Synthèse Trifocal');

% Points synthétisés par la géométrie épipolaire
plot(synth_pts3_epipolar(:, 1), synth_pts3_epipolar(:, 2), 'b+', 'DisplayName', 'Synthèse Épipolaire');

legend('show');
title('Comparaison des méthodes de synthèse sur Image 3');
hold off;


%%%
%% Fonctions
%%%

function F = compute_fundamental_matrix(pts1, pts2)
    N = size(pts1, 1);
    A = zeros(N, 9);

    % Construire la matrice A pour les correspondances
    for i = 1:N
        x1 = pts1(i, 1); y1 = pts1(i, 2);
        x2 = pts2(i, 1); y2 = pts2(i, 2);
        A(i, :) = [x2 * x1, x2 * y1, x2, y2 * x1, y2 * y1, y2, x1, y1, 1];
    end

    % Appliquer la décomposition SVD pour trouver F
    [~, ~, V] = svd(A);
    F = reshape(V(:, end), 3, 3)';

    % Enforcer la contrainte de rang 2 sur F
    [U, S, V] = svd(F);
    S(3, 3) = 0; % Forcer le dernier singulier à 0
    F = U * S * V';

    % Normaliser F
    F = F / norm(F, 'fro');
end

% Fonction pour forcer le rang 2 d'une matrice fondamentale
function F = enforce_rank2(F)
    [U, S, V] = svd(F);
    S(3, 3) = 0; % Forcer le dernier singulier à 0
    F = U * S * V';
end

% Fonction pour trouver l'intersection des droites épipolaires
function intersection = intersect_epipolar_lines(line1, line2)
    % line1, line2 : Droites épipolaires en coordonnées homogènes (3x1)
    % intersection : Intersection des deux droites (1x3 en homogène)
    
    % Calcul de l'intersection (produit vectoriel)
    intersection_hom = cross(line1, line2);

    % Normaliser pour obtenir les coordonnées homogènes
    intersection = intersection_hom / intersection_hom(3);
end

%
% Fonction pour construire la matrice A
function A = construct_matrix_A(p1, p2)
    num_points = size(p1, 1);
    A = zeros(num_points, 9);
    for i = 1:num_points
        x1 = p1(i, 1); y1 = p1(i, 2);
        x2 = p2(i, 1); y2 = p2(i, 2);
        A(i, :) = [x2*x1, x2*y1, x2, y2*x1, y2*y1, y2, x1, y1, 1];
    end
end

function points_proj = synthesize_points(p1, p2, F13, F23)
    num_points = size(p1, 1);
    points_proj = zeros(num_points, 2);
    for i = 1:num_points
        % Ligne épipolaire dans image 3 depuis p1 et F13
        l1 = F13 * [p1(i, :), 1]';
        % Ligne épipolaire dans image 3 depuis p2 et F23
        l2 = F23 * [p2(i, :), 1]';
        % Intersection des deux lignes
        A = [l1(1), l1(2); l2(1), l2(2)];
        b = -[l1(3); l2(3)];
        points_proj(i, :) = (A \ b)';
    end
end


function [points_norm, T] = normalize_points(points)
    % Calcul du barycentre
    centroid = mean(points);
    points_centered = points - centroid;

    % Calcul de la distance moyenne au centre
    avg_dist = mean(sqrt(sum(points_centered.^2, 2)));

    % Facteur d'échelle
    scale = sqrt(2) / avg_dist;

    % Matrice de normalisation
    T = [scale, 0, -scale * centroid(1);
         0, scale, -scale * centroid(2);
         0, 0, 1];

    % Points normalisés
    points_homog = [points, ones(size(points, 1), 1)]'; % Homogènes
    points_norm_homog = T * points_homog;
    points_norm = points_norm_homog(1:2, :)'; % Retour aux coordonnées cartésiennes
end

function T = compute_trifocal_tensor(pts1, pts2, pts3)
    % Input:
    % pts1, pts2, pts3 - Matrices Nx2 des correspondances de points dans les images 1, 2 et 3.
    
    % Construction de la matrice A pour les relations trilitères
    num_points = size(pts1, 1);
    A = zeros(num_points, 27);

    for i = 1:num_points
        x1 = pts1(i, 1); y1 = pts1(i, 2);
        x2 = pts2(i, 1); y2 = pts2(i, 2);
        x3 = pts3(i, 1); y3 = pts3(i, 2);

        % Remplir les coefficients pour les relations trilitères
        A(i, :) = kron([x1, y1, 1], kron([x2, y2, 1], [x3, y3, 1]));
    end

    % Résolution par SVD
    [~, ~, V] = svd(A);
    T = reshape(V(:, end), [3, 3, 3]); % Le tenseur trifocal
end

function pts3 = synthesize_trifocal(pts1, pts2, T)
    % Input:
    % T - Tenseur trifocal (3x3x3)
    % pts1, pts2 - Matrices Nx2 des points correspondants dans les images 1 et 2.
    % Output:
    % pts3 - Matrice Nx2 des points projetés dans l'image 3.
    
    pts1_h = [pts1, ones(size(pts1, 1), 1)]; 
    pts2_h = [pts2, ones(size(pts2, 1), 1)];
    
    num_points = size(pts1, 1);
    pts3_h = zeros(num_points, 3); 

    for i = 1:num_points
        % Formule de synthèse avec le tenseur trifocal
        x1 = pts1_h(i, :); % Point homogène dans l'image 1
        x2 = pts2_h(i, :); % Point homogène dans l'image 2

        % Relation trilinéaire pour chaque colonne du tenseur
        l3_1 = squeeze(T(:, :, 1)) * x1'; 
        l3_2 = squeeze(T(:, :, 2)) * x1'; 
        l3_3 = squeeze(T(:, :, 3)) * x1'; 

        % Synthèse du point dans l'image 3
        A = [x2(1) * l3_3' - l3_1'; x2(2) * l3_3' - l3_2'];
        [~, ~, V] = svd(A);
        pts3_h(i, :) = V(:, end)'; % Dernière colonne de V pour le point projeté
    end

    % Retour aux coordonnées cartésiennes
    pts3 = pts3_h(:, 1:2) ./ pts3_h(:, 3); % Normalisation homogène
end

function T_denorm = denormalize_trifocal_tensor(T_norm, T1, T2, T3)
    % Dénormalisation du tenseur trifocal
    % T_norm : Tenseur trifocal normalisé (3x3x3)
    % T1, T2, T3 : Matrices de normalisation des images 1, 2 et 3
    % T_denorm : Tenseur trifocal dénormalisé (3x3x3)

    T_denorm = zeros(3, 3, 3);
    for i = 1:3
        % Appliquer les transformations de dénormalisation
        T_denorm(:, :, i) = T3' * T_norm(:, :, i) * T2 * T1';
    end
end


