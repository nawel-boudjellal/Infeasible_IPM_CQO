% =========================================================
% This file contains a collection of examples of
% Convex Quadratic Programming (CQP) problems.
%
% General form of the CQP problem:
%
%       min     (1/2)*x'*Q*x + c'*x
%
%       s.t.    A*x = b
%               x >= 0
%
% where Q is a symmetric positive semidefinite matrix,
% A is a full row-rank matrix, and b and c are given vectors.
%
% =========================================================
% =========================================================
%% Example 01
m = 3;
n = 5;

% Matrix A
A = [0.2 0.1 0   0   0;
    0   0.2 0.1 0   0;
    0   0   0.2 0.1 0.1];

% Symmetric positive definite matrix Q
Q = diag([2 3 4 5 6]);

% Vector b
b = [0.3; 0.3; 0.4];

% Objective vector c
c = [2; -1; 3; -2; 1];
% =========================================================
%% Example 02
m = 7;
n = 12;

% Matrix A
A = [0.2 0.1 0   0   0   0   0   0   0   0   0   0;
    0   0.2 0.1 0   0   0   0   0   0   0   0   0;
    0   0   0.2 0.1 0   0   0   0   0   0   0   0;
    0   0   0   0.2 0.1 0   0   0   0   0   0   0;
    0   0   0   0   0.2 0.1 0   0   0   0   0   0;
    0   0   0   0   0   0.2 0.1 0   0   0   0   0;
    0   0   0   0   0   0   0.2 0.1 0.1 0.1 0.1 0.1];

% Matrix Q (symmetric positive definite)
Q = diag([2 3 4 5 6 7 8 9 10 11 12 13]);

% Positive feasible point
x0 = [1; 0.5; 1; 1; 0.5; 1; 0.5; 1; 0.8; 0.6; 0.7; 0.9];

% Vector b
b = A*x0;

% Objective vector c
c = [2; -1; 3; -2; 1; 4; -3; 2; 5; -4; 3; -2];

% =========================================================
% =========================================================
%% Example 03
m = 10;
n = 15;

% Construction of matrix A
A = zeros(m,n);

for i = 1:m
    for j = 1:n
        if i == j
            A(i,j) = abs(0.2);
        elseif j == i + 1
            A(i,j) = abs(0.1);
        end
    end
end

% Construction of matrix Q
Q = zeros(n,n);

for i = 1:n
    for j = 1:n
        if i == j
            Q(i,j) = 2;
        elseif abs(i-j) == 1
            Q(i,j) = abs(0.1);
        else
            Q(i,j) = 0;
        end
    end
end

% Vector b
b = [0.18; 0.28; 0.30; 0.21; 0.29; ...
    0.29; 0.18; 0.21; 0.34; 0.22];

% Vector c
c = [2; -1; 3; -2; 4; -3; 1; 5; ...
    -4; 2; -2; 3; -1; 4; -3];

% =========================================================
%% Example 04 with variable size
m=100;
n=2*m;
A=zeros(m,n);
for i=1:m
    for j=1:n
        if (i==j||j==i+m) 
            A(i,j)=1/2;
        end
    end
end
%%%%%%%%%%%
Q=1/2*ones(n,n);
%%%%%%%%%%%%%%%%%
c=zeros(n,1);
b=zeros(m,1);
for i=1:m
    c(i)=-1/2;
    b(i)=1;
end
% =========================================================