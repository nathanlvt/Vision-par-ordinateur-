function H = estim_homographie(scene_points, image_points)
    
    % Estimer l'homographie avec les 50 premiers points
    A = []; % Initialiser la matrice A pour l'estimation



    for i = 1:length(scene_points)
        x = scene_points(i, 1);
        y = scene_points(i, 2);
        x_prime = image_points(i, 1);
        y_prime = image_points(i, 2);
        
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
end
