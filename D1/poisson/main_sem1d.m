% Solve the following boundary value problem using the spectral method:
%
%   -d^2u/dx^2 = pi^2 * sin(pi*x),   x in (0, 1),
%   u(0) = u(1) = 0.
%
% The analytical solution is u(x) = sin(pi*x). 

% main_sem1d.m
clear; clc;

p = 4;% Use a 4th-degree polynomial on each element, i.e., 5 interpolation nodes per element.
Ne = 4;% Number of elements
edges = linspace(0, 1, Ne + 1);% Boundary of each element
bc_values=[0;0];% Boundary condition value (here it is 0)
f = @(x) pi^2 * sin(pi*x);% Function f
u_exact = @(x) sin(pi*x);% Analytical solution

[xi,w]=gll_nodes_weights(p);% Get nodes and weights

D = lagrange_diff_matrix(xi);% Get the differentiation matrix D on [-1, 1]

% Obtain global nodal coordinates X and the global node indices
% corresponding to local nodes in each element
[X,conn] = init_global_data(edges, xi);

% Assemble the stiffness matrix and load vector
[K, F] = assemble_global_system(X, conn, D, w, f);


bc = [1; length(X)];% Get boundary node indices
U = solve_dirichlet_system(K, F, bc, bc_values);%solve for U


%check
%U and u_exact(X)
