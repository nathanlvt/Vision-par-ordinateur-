%%% Exercice 6 - Calibration de la Caméra avec des Homographies

clc; clear all; close all;
%%
addpath("..\function\");

%% Chargement des données de la mire et des points 2D des images
% Q1)
mireXY = load("mireXY.txt");

% Charger les points 2D et calculer les homographies
homographies = cell(1, 10); % Cellule pour stocker les homographies
for i = 1:10
    pts2D = load(['pts2D_' num2str(i) '.txt']);
    homographies{i} = estim_homographie(mireXY, pts2D'); % Calculer l'homographie pour chaque image
end

%% Q2)
B = []; % Initialiser la matrice

for i = 1:length(homographies)
    h = homographies{i};
    h11 = h(1,1); h12 = h(1,2); 
    h21 = h(2,1); h22 = h(2,2); 
    h31 = h(3,1); h32 = h(3,2); 

    % Construct the equations for h1 and h2
    B = [B;
         h11^2 - h12^2, 2*(h11*h21 - h12*h22), 2*(h11*h31 - h12*h32), h21^2 - h22^2, 2*(h21*h31 - h22*h32), h31^2 - h32^2;
         h11*h12, h11*h22 + h21*h12, h11*h32 + h31*h12, h21*h22, h21*h32 + h31*h22, h31*h32];
end

%% 
% Solve for the intrinsic parameters using SVD
[~, ~, D] = svd(B);
b = D(:, end);
   
% Construct K* from b (up to scale)
K_star = [b(1), b(2), b(3); 
          b(2), b(4), b(5); 
          b(3), b(5), b(6)];
K_star = inv(K_star);
K = K_star/K_star(3,3);

A = chol(K, 'lower');  % trigonalisation
    
% Extraire les paramètres intrinsèques
alpha_u = A(1,1);  % Focale en x
alpha_v = A(2,2);  % Focale en y
u0 = K(1,3);  % Coordonnée x du point principal
v0 = K(2,3);  % Coordonnée y du point principal

A = [alpha_u, 0, u0;
    0, alpha_v, v0;
    0, 0, 1]

%% Q3) Pose de la mire relative à chaque image 

poses = computePoses(homographies, A);

% Affichage des résultats
for i = 1:length(poses)
    disp(['Image ', num2str(i), ':']);
    disp('Rotation R:');
    disp(poses(i).R);
    disp('Translation t:');
    disp(poses(i).t);
end

