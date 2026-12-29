function [M, K] = assemble_acoustic_matrices(X, Y, conn, xi, w, D, rho, c)
% ASSEMBLE_ACOUSTIC_MATRICES  Assemble global mass and stiffness matrices
% for the 2D acoustic wave equation using quadrilateral spectral elements.
%
%   [M, K] = assemble_acoustic_matrices(X, Y, conn, xi, w, D, rho, c)
%
%   Inputs:
%     X, Y  : global nodal coordinates (Ng x 1)
%     conn  : element connectivity matrix (Ne x nloc),
%             row e lists global node indices of element e
%     xi    : 1D local GLL node coordinates on [-1, 1] (length n)
%     w     : 1D GLL quadrature weights (length n)
%     D     : 1D differentiation matrix on local nodes (n x n)
%     rho   : density (scalar or per-element value)
%     c     : acoustic wave speed (scalar)
%
%   Outputs:
%     M     : global mass matrix (sparse, Ng x Ng)
%     K     : global stiffness matrix (sparse, Ng x Ng)
%
%   The weak form of the acoustic equation gives
%       M * d^2u/dt^2 + K * u = f,
%   with M ~ 1/(rho*c^2) and K ~ (1/rho) * grad(N)'*grad(N).

% Ensure column vectors
X = X(:);
Y = Y(:);
w = w(:);
% Number of local nodes per direction and per element
n = numel(xi);
nloc = n * n;
% Total number of global nodes and elements
Ng = numel(X);
Ne = size(conn, 1);
% Preallocate global sparse matrices
M = sparse(Ng, Ng);
K = sparse(Ng, Ng);
% Loop over elements
for e = 1:Ne
    % Global node indices and physical coordinates of element e
    idx = conn(e, :);
    xe = X(idx);
    ye = Y(idx);
    % Element mass and stiffness matrices
    Me = zeros(nloc, nloc);
    Ke = zeros(nloc, nloc);
    % Loop over 2D GLL quadrature points
    for j = 1:n
        for i = 1:n
            % Local quadrature point index
            q = i + (j - 1) * n;
            %% 1. Derivatives of all basis functions in reference coords
            dN_dxi  = zeros(1, nloc);
            dN_deta = zeros(1, nloc);
            dN_dxi((j - 1) * n + (1:n)) = D(i, :);
            dN_deta(i + (0:n-1) * n)    = D(j, :);
            %% 2. Geometric derivatives at the current quadrature point
            x_xi  = dN_dxi  * xe;
            x_eta = dN_deta * xe;
            y_xi  = dN_dxi  * ye;
            y_eta = dN_deta * ye;
            % Jacobian determinant
            detJ = x_xi * y_eta - x_eta * y_xi;
            % Check that the mapping is valid and orientation is positive
            if ~isfinite(detJ) || detJ <= 0
                error('Element %d, quadrature point %d: detJ is non-positive or invalid', e, q);
            end
            %% 3. Transform derivatives to physical coordinates
            dN_dx = ( y_eta * dN_dxi - y_xi  * dN_deta) / detJ;
            dN_dy = (-x_eta * dN_dxi + x_xi  * dN_deta) / detJ;
            %% 4. Quadrature weight (includes Jacobian)
            weight = w(i) * w(j) * detJ;
            % Mass matrix contribution
            Me(q, q) = Me(q, q) + weight / (rho * c^2);
            % Stiffness matrix contribution
            Ke = Ke + (weight / rho) * ...
                (dN_dx.' * dN_dx + dN_dy.' * dN_dy);
        end
    end
    % Assemble element matrices into global sparse matrices
    M(idx, idx) = M(idx, idx) + Me;
    K(idx, idx) = K(idx, idx) + Ke;

end
end