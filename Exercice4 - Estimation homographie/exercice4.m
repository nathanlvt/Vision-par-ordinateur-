%%% Exercice 4 - Estimation homographie

addpath("..\Exercice1 - Matrice de projection\")
%%
% Charger les données
scene_points_full = load('pts2dscene.txt'); % Coordonnées des points dans la scène
image_points_full = load('pts2dimage.txt'); % Coordonnées des points dans l'image

% Sélectionner les 50 premiers points (déjà utilisés pour l'homographie)
scene_points_used = scene_points_full(1:50, :);
image_points_used = image_points_full(1:50, :);

% Sélectionner les 50 points restants pour la vérification
scene_points_remaining = scene_points_full(51:end, :);
image_points_remaining = image_points_full(51:end, :);

%%
% Estimer l'homographie avec les 50 premiers points
A = []; % Initialiser la matrice A pour l'estimation

for i = 1:50
    x = scene_points_used(i, 1);
    y = scene_points_used(i, 2);
    x_prime = image_points_used(i, 1);
    y_prime = image_points_used(i, 2);
    
    % Ajouter les équations pour chaque point
    A = [A;
        -x, -y, -1, 0, 0, 0, x_prime * x, x_prime * y, x_prime;
         0, 0, 0, -x, -y, -1, y_prime * x, y_prime * y, y_prime];
end

% Utiliser la SVD pour résoudre A * h = 0
[~, ~, V] = svd(A);
h = V(:, end); % Prendre le dernier vecteur singulier comme solution
H = reshape(h, 3, 3)'; % Reshaper pour obtenir la matrice homographie

% Normaliser l'homographie pour que H(3,3) = 1
H = H / H(end);

%%
% Projeter les points restants pour vérifier l'homographie
num_points = size(scene_points_remaining, 1);
projected_points = zeros(num_points, 2);

for i = 1:num_points
    point = [scene_points_remaining(i, :), 1]'; % Ajouter la coordonnée homogène
    projected_point = H * point; % Appliquer l'homographie
    projected_points(i, :) = projected_point(1:2) ./ projected_point(3); % Convertir en coordonnées cartésiennes
end

%%
% Calculer les erreurs euclidiennes entre les points projetés et les vrais points
errors = sqrt(sum((projected_points - image_points_remaining) .^ 2, 2));

% Moyenne des erreurs euclidiennes
mean_error = mean(errors);

% Afficher les résultats
disp(['Erreur euclidienne moyenne : ', num2str(mean_error)]);

%%
% Charger la matrice de rotation et le vecteur de translation
R = load('R1.txt'); 
t = load('t1.txt'); 

% Définir un vecteur normal au plan dans le repère de la scène
n_scene = [0; 0; 1]; 

% Calculer le vecteur normal dans le repère de l'image
n_image = R * n_scene;

% Afficher le vecteur normal dans le repère de l'image
disp('Vecteur normal au plan dans le repère de l''image :');
disp(n_image);
