function [R, Q] = rqDecomposition(A)
    % Appliquer une décomposition QR inversée pour obtenir RQ
    [Q, R] = qr(flipud(A)');
    R = flipud(R');
    Q = flipud(Q');
end