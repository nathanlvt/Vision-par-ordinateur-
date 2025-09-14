%%% Matrice essentille et mouvement

clc; clear all; close all;

%%
pts2D_1 = load("2dpts_1.txt");
pts2D_2 = load("2dpts_2.txt");

A1 = load("A1.txt");
A2 = load("A2.txt");

%% Q1)
num_pts = size(pts2D_1, 1);



P1_hat= [];
P2_hat = [];

for i=1:num_pts 
    u1 = pts2D_1(1);
    v1 = pts2D_1(2);

    u2 = pts2D_2(1);
    v2 = pts2D_2(2);

    P1_hat = [P1_hat inv(A1) * [u1 v1 1]'];
    P2_hat = [P2_hat inv(A2) * [u2 v2 1]'];
end

%% Q2)

A = [];

for i=1:300
    x1 = P1_hat(1, i);
    y1 = P1_hat(2, i);
    z1 = P1_hat(3, i);

    x2 = P2_hat(1, i);
    y2 = P2_hat(2, i);
    z2 = P2_hat(3, i);
    
    A = [A;
        x1*x2 x2*y1 x2*z1 x1*y2 y2*y1 z1*y2 z2*x1 z2*y1 z1*z2];
end
%%
[~, ~, D] = svd(A);
b = D(:, end);

b = reshape(b, [3,3])






