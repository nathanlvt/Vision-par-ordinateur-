%%% Exercice 9 - Géométrie épipolaire - cas non linéaire

clc; clear; close all;

global pts1_hom_noisy;
global pts2_hom_noisy;

%% Q1 et Q2
pts1 = load('2dpts_1.txt'); 
pts2 = load('2dpts_2.txt'); 

pts1_hom = [pts1, ones(size(pts1, 1), 1)];
pts2_hom = [pts2, ones(size(pts2, 1), 1)];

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
S(3, 3) = 0; % Forcer le rang à 2
F = U * S * V';

% Normaliser F pour une comparaison cohérente
F = F / norm(F, 'fro');
F = F * sign(F(1, 1));
disp('Matrice fondamentale calculée (F) :');
disp(F);


%% Ajouter du bruit et effectuer l'optimisation
% Définir les niveaux de bruit (sigma = 0, 0.5, 1 pixels)
sigma_values = [0, 0.5, 1];

for sigma = sigma_values
    % Ajouter du bruit gaussien aux coordonnées des points
    pts1_noisy = pts1 + sigma * randn(size(pts1)); % Bruit sur pts1
    pts2_noisy = pts2 + sigma * randn(size(pts2)); % Bruit sur pts2

    % Homogénéiser les points bruités
    pts1_hom_noisy = [pts1_noisy, ones(size(pts1_noisy, 1), 1)];
    pts2_hom_noisy = [pts2_noisy, ones(size(pts2_noisy, 1), 1)];

    % Calcul de l'erreur épipolaire avant optimisation
    mean_error_before = compute_epipolar_error(F, pts1_hom_noisy, pts2_hom_noisy);

    % Initialiser F à partir du résultat SVD
    F_vec_init = F(:); % On applatie le vect
    F_vec_init = F_vec_init / F_vec_init(end); % Normalisation
    F_vec_init = F_vec_init(1:end-1,:); % Vecteur de taille 8 sans le 1 (pour éviter la convergence vers 0

    % Définir la fonction de coût
    % cost_function = @(F_vec) epipolar_cost(F_vec, pts1_hom_noisy, pts2_hom_noisy);

    % cost_function = @(F_vec) epipolar_cost(F_vec);

    % Options pour lsqnonlin
    options = optimoptions('lsqnonlin', 'Algorithm', 'levenberg-marquardt', 'Display', 'iter', 'TolFun', 1e-12, 'TolX',1e-12);

    % Optimisation
    F_vec_optimized = lsqnonlin(@epipolar_cost, F_vec_init, [], [], options);
    
    F_vec_optimized = [F_vec_optimized; 1];

    % Reshaper le résultat en matrice 3x3
    F_optimized = reshape(F_vec_optimized, 3, 3);

    % Normaliser F pour comparaison
    F_optimized = F_optimized / norm(F_optimized, 'fro');

    % Calcul de l'erreur épipolaire moyenne après optimisation
    mean_error_after = compute_epipolar_error(F_optimized, pts1_hom_noisy, pts2_hom_noisy);

    % Afficher les résultats
    disp(['Sigma = ', num2str(sigma), ' pixels']);
    disp('Erreur épipolaire moyenne AVANT optimisation :');
    disp(mean_error_before);
    disp('Erreur épipolaire moyenne APRES optimisation :');
    disp(mean_error_after);
    disp('Matrice fondamentale optimisée (F_optimized) :');
    disp(F_optimized);
end

%% Fonction : Calcul du coût épipolaire
function error = epipolar_cost(F_vec)
    
    global pts1_hom_noisy;
    global pts2_hom_noisy;
    
    F_vec =  [F_vec; 1];

    F = reshape(F_vec, 3, 3); % Reshape du vecteur en matrice 3x3
    N = size(pts1_hom_noisy, 1); % Nombre de points
    error = zeros(2*N, 1); % Initialisation du vecteur d'erreurs
    j=1;
    for i = 1:N
        % Point homogène dans l'image 1
        x1 = pts1_hom_noisy(i, :)';
        
        % Point homogène dans l'image 2
        x2 = pts2_hom_noisy(i, :)';
        
        % Droite épipolaire dans l'image 2
        l2 = F * x1;

        l1= F' * x2;
        
        % Distance épipolaire dans l'image 2
        error(j) = (l2' * x2) / sqrt(l2(1)^2 + l2(2)^2);
        j=j+1;
        error(j) = (l1' * x1) / sqrt(l1(1)^2 + l1(2)^2);
        % Pas de valeur abs
    end
end

%% Fonction : Calcul de l'erreur épipolaire moyenne
function mean_error = compute_epipolar_error(F, pts1, pts2)
    N = size(pts1, 1); % Nombre de points
    total_error = 0;

    for i = 1:N
        % Point homogène dans l'image 1
        x1 = pts1(i, :)';
        
        % Point homogène dans l'image 2
        x2 = pts2(i, :)';
        
        % Droite épipolaire dans l'image 2
        l2 = F * x1;
        
        % Distance épipolaire dans l'image 2
        total_error = total_error + abs(l2' * x2) / sqrt(l2(1)^2 + l2(2)^2);
    end

    % Calcul de l'erreur moyenne
    mean_error = total_error / N;
end
