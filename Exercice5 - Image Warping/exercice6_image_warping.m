
%%% Exercice 6 - Image Warping

% Chargement des images
img_fond = imread('t2.pgm');
img_overlay = imread('prega.pgm');

figure;
imshow(img_fond);
title('Cliquez sur les 4 points pour définir les coins de img_overlay');

% Sélection des points de destination en cliquant sur img_fond
% (Premier clic : coin supérieur gauche, puis sens horaire)
[x_coords, y_coords] = ginput(4);
points_dest = [x_coords, y_coords];

% Dimensions de l'image img_overlay
[nb_lignes_overlay, nb_cols_overlay] = size(img_overlay);

% Points source (coins de img_overlay)
points_src = [1, 1;
              nb_cols_overlay, 1;
              nb_cols_overlay, nb_lignes_overlay;
              1, nb_lignes_overlay];

% Calcul de l'homographie
H_mat = estim_homographie(points_src, points_dest);
H_inv_mat = inv(H_mat);

% Conversion des images en format double pour la superposition
img_fond = im2double(img_fond);
img_overlay = im2double(img_overlay);
[nb_lignes_fond, nb_cols_fond] = size(img_fond);

% Création d'une copie de img_fond pour y stocker le résultat
resultat = img_fond;

for col = 1:nb_cols_fond
    for ligne = 1:nb_lignes_fond
        % Application de l'homographie inverse pour trouver la position correspondante dans img_overlay
        pos_src = H_inv_mat * [col; ligne; 1];
        x_src = pos_src(1) / pos_src(3);
        y_src = pos_src(2) / pos_src(3);
        
        % Vérification que la position source est dans les limites de img_overlay
        if x_src >= 1 && x_src <= nb_cols_overlay && y_src >= 1 && y_src <= nb_lignes_overlay
            pixel_val = interpBilineaire(img_overlay, x_src, y_src);
            
            resultat(ligne, col) = pixel_val;
        end
    end
end

imshow(resultat);
title('Superposition de img_overlay sur img_fond');



