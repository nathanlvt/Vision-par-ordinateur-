%%% Exercice 1 - Matrice de projection
%%
R = load("R1.txt");
t = load("t1.txt");

%% Q1)
alpha_u = 800;
alpha_v = 800;
gamma = 0;
u0 = 256;
v0 = 256;

A = [alpha_u gamma u0;
    0 alpha_v v0;
    0 0 1];

%% Q2)
I = R*R';
determinant = det(R);

%% Q3)
P = A*[R R*t];