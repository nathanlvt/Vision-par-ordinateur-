%% Exercice 8
close all; clear;

A1 = load('A1.txt');
A2 = load('A2.txt'); 

pts1 = load('2dpts_1.txt');
pts2 = load('2dpts_2.txt');

pts1_hom = [pts1 ones(size(pts1, 1), 1)];
pts2_hom = [pts2 ones(size(pts2, 1), 1)];

p1_hat = (A1 \ pts1_hom')';
p2_hat = (A2 \ pts2_hom')';

n = size(p1_hat, 1);
A = [p2_hat(:, 1) .* p1_hat(:, 1), ...
     p2_hat(:, 1) .* p1_hat(:, 2), ...
     p2_hat(:, 1), ...
     p2_hat(:, 2) .* p1_hat(:, 1), ...
     p2_hat(:, 2) .* p1_hat(:, 2), ...
     p2_hat(:, 2), ...
     p1_hat(:, 1), ...
     p1_hat(:, 2), ...
     ones(n, 1)];

[~, ~, V] = svd(A);
E = reshape(V(:, end), 3, 3)'; 

[U, S, V] = svd(E);
S(3, 3) = 0;
E = U * S * V';

% La matrice essentielle E est maintenant calculée
disp('Matrice essentielle E :');
disp(E);
disp('Diagonale de la matrice D de la SVD :');
disp(S);

%% Reconstruction de la scène 3D à partir des points projetés

%on teste les signes possibles
figure;
plot_idx = 1;
num_points=size(pts1, 1);

for a = -1:2:1
    for b = -1:2:1       

        t = a * U * [0; 0; 1]; 
        R = U * [0, 1, 0; -1, 0, 0; 0, 0, b] * V'; 
        R = det(R) * R;
        Mhat1 = [A1, zeros(3, 1)];  
        Mhat2 = [A2 * R, A2 * t];   

        X_scene = [];

        % Reconstruction 3D de chaque point
        for i = 1:num_points
            x1 = pts1(i, :);
            x2 = pts2(i, :);

            A = [
                x1(1) * Mhat1(3,:) - Mhat1(1,:);
                x1(2) * Mhat1(3,:) - Mhat1(2,:);
                x2(1) * Mhat2(3,:) - Mhat2(1,:);
                x2(2) * Mhat2(3,:) - Mhat2(2,:)];

            [~, ~, V2] = svd(A);
            X_reconstruit = V2(:, end);
            X_reconstruit = X_reconstruit(1:3) / X_reconstruit(4); 

            X_scene = [X_scene; X_reconstruit'];
        end

        subplot(2, 2, plot_idx);
        plot3(X_scene(:, 1), X_scene(:, 2), X_scene(:, 3), 'bo');
        xlabel('X'); ylabel('Y'); zlabel('Z');
        title(['Reconstruction 3D - a = ', num2str(a), ', b = ', num2str(b)]);
        grid on;

        plot_idx = plot_idx + 1;
    end    
end