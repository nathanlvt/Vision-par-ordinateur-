close all; clear;
format long;
load('data.mat');

num_views = size(Fs, 3);
tolerance = 1e-6;
max_iters = 100;
A_est = A(:); % Initial intrinsic matrix estimate, flattened into a vector

wij = ones(num_views);

% Cost function: Mendonça-Cipolla method
cost_function = @(A_flat) calculate_cost(A_flat, Fs, wij);

% Run optimization
A_opt_flat = fminsearch(cost_function, A_est);
A_opt = reshape(A_opt_flat, [3, 3]);
disp('Final estimated intrinsic parameters:');
disp(A_opt);

% Function to calculate the Mendonça-Cipolla cost
function cost = calculate_cost(A_flat, Fs, wij)
    A = reshape(A_flat, [3, 3]);
    num_views = size(Fs, 3);
    cost = 0;
    for i = 1:num_views
        for j = i+1:num_views
            Fij = Fs(:,:,i,j);
            Eij = A' * Fij * A;
            [~, S, ~] = svd(Eij);
            sigma1 = S(1,1);
            sigma2 = S(2,2);

            % Mendonça-Cipolla cost function
            cost = cost + wij(i,j) * (sigma1 - sigma2)^2 / sigma2;
        end
    end

    % Normalize by total weight
    total_weight = sum(wij(:));
    cost = cost / total_weight;
end
