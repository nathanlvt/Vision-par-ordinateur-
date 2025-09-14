function valeur = interpBilineaire(img, x, y)
    % Interpolation bilinéaire pour obtenir la valeur du pixel à des coordonnées non entières (x, y)
    
    % Coordonnées entières encadrant (x, y)
    x1 = floor(x);
    x2 = ceil(x);
    y1 = floor(y);
    y2 = ceil(y);
    
    % Vérification que les coordonnées sont dans les limites de l'image
    if x1 < 1 || x2 > size(img, 2) || y1 < 1 || y2 > size(img, 1)
        valeur = 0; % Retourne 0 si en dehors des limites
        return;
    end
    
    % Valeurs des pixels aux coins
    coin_11 = img(y1, x1);
    coin_21 = img(y1, x2);
    coin_12 = img(y2, x1);
    coin_22 = img(y2, x2);
    
    % Calcul de l'interpolation bilinéaire
    valeur = coin_11 * (x2 - x) * (y2 - y) + ...
             coin_21 * (x - x1) * (y2 - y) + ...
             coin_12 * (x2 - x) * (y - y1) + ...
             coin_22 * (x - x1) * (y - y1);
end
