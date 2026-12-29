%% main_acoustic2d.m
% 2D acoustic wave equation solver using quadrilateral spectral elements
% (GLL nodes) and explicit central-difference time stepping.
clear; clc;
%Spatial discretization and physical parameters
pOrder = 4;              % Polynomial degree in each direction
Nelx = 20;               % Number of elements in x direction
Nely = 20;               % Number of elements in y direction
xRange = [0, 1];         % Domain bounds in x
yRange = [0, 1];         % Domain bounds in y
rho = 1.0;               % Density (constant for now)
c = 1.0;                 % Wave speed (constant for now)
%Time settings
tFinal = 1.0;            % Final simulation time
dt = 0.001;              % TODO: choose based on stability condition
Nt = ceil(tFinal / dt);  % Number of time steps
dt = tFinal / Nt;        % Adjust dt so the last step hits tFinal exactly
%GLL nodes, weights, and 1D differentiation matrix
[xi, w] = gll_nodes_weights(pOrder);
D = lagrange_diff_matrix(xi);
%Build the 2D quadrilateral mesh
% X, Y           : physical coordinates of global nodes
% conn(e,:)      : global node indices of local nodes in element e
% boundaryNodes  : global indices of boundary nodes
[X, Y, conn, boundaryNodes] = ...
    make_quad_mesh(xRange, yRange, Nelx, Nely, xi);
Ng = length(X);          % Total number of global nodes
%Assemble global mass and stiffness matrices
% The geometric mapping is evaluated at each GLL quadrature point,
% so the Jacobian may vary from point to point.
[M, K] = assemble_acoustic_matrices( ...
    X, Y, conn, xi, w, D, rho, c);
%Define the acoustic source
% (source function is provided externally as source(t, X, Y))
% With GLL collocation, M is typically diagonal;
% extract its diagonal for explicit time stepping.
Mdiag = diag(M);
%Initial and boundary conditions
p_now = zeros(Ng, 1);    % p(x,y,0)
v_now = zeros(Ng, 1);    % p_t(x,y,0)
bc = boundaryNodes(:);                % Boundary node indices (column vector)
free = setdiff((1:Ng)', bc);          % Interior (free) node indices
bc_values = zeros(numel(bc), 1);      % Prescribed boundary values (p = 0)
%bc_values = 2*ones(numel(bc), 1);    % Alternative non-zero boundary values
K_ff = K(free, free);                 % Stiffness submatrix for free nodes
K_fb = K(free, bc);                   % Coupling between free and boundary nodes
mass_free = Mdiag(free);              % Diagonal mass entries for free nodes
boundary_term = K_fb * bc_values;     % Known boundary contribution
% Enforce fixed pressure boundary p = 0
p_now(boundaryNodes) = bc_values;
v_now(boundaryNodes) = 0;
% Initial acceleration: M*a0 = F(0) - K*p(0)
F_now = source(0, X, Y);
a_now = zeros(Ng, 1);
a_now(free) = ...
    (F_now(free) - K_ff*p_now(free) - boundary_term) ...
    ./ mass_free;
% If M is not diagonal, use:
%a_now = M \ (F_now - K*p_now);
% Previous time level p^{-1} needed by central differences
p_prev = p_now - dt*v_now + 0.5*dt^2*a_now;
p_prev(bc) = bc_values;               % Enforce boundary values at p^{-1}
%Time stepping
% Save snapshots at several times to visualize wave propagation later
saveEvery = 10;                        % Snapshot interval (in steps)
numSaved = ceil(Nt/saveEvery) + 1;     % Number of snapshots to store
snapshots = zeros(Ng, numSaved);       % Pressure fields at saved times
times = zeros(1, numSaved);            % Corresponding time values
snapshots(:,1) = p_now;
times(1) = 0;
saveIndex = 2;
for n = 1:Nt
    % Time corresponding to p_now before the update
    t_now = (n-1)*dt;
    F_now = source(t_now, X, Y);
    % Right-hand side for interior equations, with known boundary
    % contribution subtracted explicitly
    rhs_free = F_now(free) ...
             - K_ff*p_now(free) ...
             - boundary_term;
    % Next time level
    p_next = zeros(Ng, 1);
    % Prescribe boundary values
    p_next(bc) = bc_values;
    % Update only interior degrees of freedom (explicit central difference)
    p_next(free) = 2*p_now(free) - p_prev(free) ...
                + dt^2 * rhs_free ./ mass_free;
    % Advance the three time levels
    p_prev = p_now;
    p_now = p_next;
    % Save a snapshot, and make sure the final time is saved
    if mod(n, saveEvery) == 0 || n == Nt
        snapshots(:,saveIndex) = p_now;
        times(saveIndex) = n*dt;
        saveIndex = saveIndex + 1;
    end
end
% Display results
plot_pressure_snapshots(X, Y, conn, snapshots, times);
targetTime = 1;    % Manually set the target time here
show_wavefield_at_time( ...
    X, Y, conn, snapshots, times, targetTime);