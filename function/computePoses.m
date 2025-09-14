function poses = computePoses(H_matrices, A)
    % H_matrices : cell array contenant les matrices d'homographie pour chaque image
    % A : matrice des paramètres intrinsèques
    % Renvoie un tableau de structures avec la rotation R et la translation t pour chaque image
    
    % Calcul de l'inverse de A une seule fois
    A_inv = inv(A);
    
    % Initialiser un tableau de structures pour stocker les poses
    num_images = length(H_matrices);
    poses = struct('R', cell(1, num_images), 't', cell(1, num_images));
    
    for i = 1:num_images
        H = H_matrices{i};
        
        % Calcul de A_inv * H
        H_normalized = A_inv * H;
        
        % Extraire les colonnes pour r1, r2 et t
        r1 = H_normalized(:, 1);
        r2 = H_normalized(:, 2);
        t = H_normalized(:, 3);
        
        % Normaliser r1, r2 et t pour obtenir une base orthonormée
        norm_r1 = norm(r1);
        r1 = r1 / norm_r1;
        r2 = r2 / norm_r1;
        t = t / norm_r1;
        
        % Calculer r3 comme le produit vectoriel de r1 et r2
        r3 = cross(r1, r2);
        
        % Construire la matrice de rotation R
        R = [r1, r2, r3];
        
        % Assurer que R est une vraie matrice de rotation en appliquant la factorisation SVD
        [U, ~, V] = svd(R);
        R = U * V';
        
        % Stocker R et t dans le tableau de poses
        poses(i).R = R;
        poses(i).t = t;
    end
end