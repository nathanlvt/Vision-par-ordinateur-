function [K, R, t] = decomposeProjectionMatrix(P)
    % Extraire la matrice de rotation et translation à partir de la matrice de projection
    M = P(:, 1:3); % Sous-matrice 3x3
    [K, R] = rqDecomposition(M);
    
    % Ajuster les signes pour avoir des valeurs positives dans K
    for i = 1:3
        if K(i, i) < 0
            K(:, i) = -K(:, i);
            R(i, :) = -R(i, :);
        end
    end
    
    % Extraire t avec une méthode directe
    t = P(:, 4); % Colonne de translation
    
    % Convertir t pour qu'il corresponde au système de coordonnées de la caméra
    t = -R \ t;
end