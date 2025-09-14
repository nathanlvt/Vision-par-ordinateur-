%%% Exercice 2 - Calibrage avec mire volumique

clear;
close;

%%
point2D = load("2dpts_1.txt");
point3D = load("3dpts.txt");

%% Camera matrix estimation
B = [];
for i = 1:size(point3D, 1)

    B = [B;
         point3D(i, :) 1 0 0 0 0 -point2D(i, 1)*point3D(i, :) -point2D(i, 1) ;
         0 0 0 0 point3D(i, :) 1 -point2D(i, 2)*point3D(i, :) -point2D(i, 2)];
end

[U D V] = svd(B);
m = V(:, end); % solution de l'équation 
m = reshape(m, [4,3])';

lambda = norm(m(end, 1:3));
m = m / lambda;

%% Extracting the intrinsic parameters
m1 = m(1, 1:3);
m2 = m(2, 1:3);
m3 = m(3, 1:3);

u0 = m1 * m3';
v0 = m2 * m3';
alpha_v = sqrt(m2 * m2' - v0^2);
gamma = (m1 * m2' - u0 * v0) / alpha_v;
alpha_u = sqrt(m1 * m1' - gamma^2 - u0^2);

Mat_itraseques = [alpha_u gamma u0;
                  0 alpha_v v0;
                  0 0 1]


