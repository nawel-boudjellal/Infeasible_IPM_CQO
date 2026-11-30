%=========================================================
% Program: Main_Infeasible_IPM_CQO.m
% Author: Nawel Boudjellal
% Affiliation: University of Bouira, Algeria
% Language: MATLAB
%Date: 30/11/2026
% =========================================================
% Description:
% This program implements an infeasible interior-point
% method for solving convex quadratic optimization problems based on
% (1/t)-bound kernel functions.
%
% =========================================================
clc
clear all
% =========================================================
tic
% Numerical Example
% Define the problem data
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
% Initial Point
[m,n]=size(A);
 x=zeros(n,1);
 z=zeros(n,1);
 y=zeros(m,1);
 %%%%%%%  Initial value of \varsigma
 % varsigma = 2 for Examples 1, 2, and 4
 %varsigma=2;
 % varsigma = 5 for Example 3
varsigma=5;
%%%%%%%%%%%%%
 x=varsigma*ones(n,1);
 y=zeros(m,1);
 z=varsigma*ones(n,1);
 % =========================================================
% Checking the validity of the assumptions
h1=norm(A*ones(n,1),inf);
h2=norm(b,inf);
if h1 <= 1 && h2 <= varsigma
    disp('The hypotheses are verified')
end
 % =========================================================
%%%% Parameter values used in the algorithm
epsilon=10^(-6);
tau=1/(16*sqrt(2));
%%%%%%%%%%%%%%%%Theoretical value of \theta
   chi=sqrt(tau^2+1)+tau;
%the smallest singular value oF A
  sigma_min = min(svd(A));
  kappaA=1/sigma_min;
  theta=9/(80*(kappaA+1)*chi*n);
%%%%%%%%%%%%%%%%Practical value of \theta
%theta=9/(80*(kappaA+1)*chi*2);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mu=varsigma^2;
%% Initialization of counters
iterC = 0;  % Centering iterations
iterF = 0;  % Feasibilty iterations
iota = 1;   % Auxiliary parameter
 % =========================================================
%The initial residual vectors 
rb=b-A*x;norm1=norm(rb,2);
rc=c-A'*y+Q*x-z;norm2=norm(rc,2);
 % =========================================================
 % Derivatives of the three barrier terms (psi1, psi2, and psi3)
 % associated with the (1/t)-bounded kernel function
 %the first barrier term
 psi1=inline('1/t');
%the second barrier term 
%psi1=inline('1/t+(1/(2*((2+4*t)^2))*(tan(1-t/(2+4*t)*pi)^2))');
%the third barrier term with parameter qq
%psi1=inline('t^(-qq)/qq+(qq-1/qq)');
%qq=2;
% ==============================================================
psi1v=zeros(n,1);
while max([iota*norm1,iota*norm2,x'*z])>epsilon
       v=sqrt(x.*z/mu);
    for i=1:n
           psi1v(i)=psi1(v(i));
           %% The following command is used when the third barrier term is employed
            % psi1v(i)=psi1(qq,v(i));
    end
  %% Solving system (7) to find the search direction
  % ==============================================================
rNEW=mu.*v.*(psi1v-v);
 s=theta*iota*rb;
 t=theta*iota*rc;
%% Solving the linear system using Gaussian elimination
    L=[diag(z),zeros(n,m),diag(x);A,zeros(m,m),zeros(m,n);-Q,A',eye(n)];
    g=[rNEW;s;t];
     dellta=elimingauss(L,g);
     deltax=dellta(1:n);
     deltay=dellta(n+1:n+m);
     deltaz=dellta(m+n+1:2*n+m);
     % ==============================================================
%% Calculate the new iterate
x=x+deltax;
y=y+deltay;
z=z+deltaz;
% ==============================================================
% Checking the positivity condition
if all(x < 0) && all(s < 0)
    disp('The positivity condition is violated')
end
%% Update of parameters 
mu=(1-theta)*mu;
iota=(1-theta)*iota;
%% Checking whether the iterates are close to the central path
v=sqrt(x.*z/mu);
delta=1/2*norm(1./v-v,2);
if delta >1/sqrt(2)
    disp('the point(x,y,s) is outside of the central path') 
end
% ==============================================================
while delta>tau
  %% Solving system (3)
  % ==============================================================
r=mu*ones(n,1)-diag(x)*z;
 ss=zeros(n,1);
 tt=zeros(m,1);
  Lc=[diag(z),zeros(n,m),diag(x);A,zeros(m,m),zeros(m,n);Q,-A',-eye(n)];
    gc=[r;ss;tt];
     deltac=elimingauss(Lc,gc);
     deltaxc=deltac(1:n);
     deltayc=deltac(n+1:n+m);
     deltazc=deltac(m+n+1:2*n+m);
     % ==============================================================
   %% the new feasible step
    x=x+deltaxc;
    y=y+deltayc;
    z=z+deltazc;
%%%%%%%%%%%%%%%%%
v=sqrt(x.*z/mu);
delta=1/2*norm(1./v-v,2);
iterC=iterC+1;
end
iterF=iterF+1;

end
cpu=toc;
primal=c'*x+1/2*x'*Q*x;
dual=b'*y-1/2*x'*Q*x;
DualityGap = x'*z;
fprintf('Primal = %.10f\n', primal);
fprintf('Dual = %.10f\n', dual);
 fprintf('Duality gap      = %.12e\n',x'*z);
fprintf('IterC = %d\n', iterC);
fprintf('IterF = %d\n', iterF);
fprintf('CPU Time = %.2f seconds\n', cpu);rrb=norm(b-A*x,2);
fprintf('Primal resisual = = %.12e\n', rrb);

rrc=norm(c-A'*y+Q*x-z,2);

fprintf('Dual resisual  = %.12e\n', rrc);
rc2=norm(x.*z,2);
fprintf('complementarity norm = = %.12e\n', rc2);
