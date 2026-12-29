function [X, Y, conn, boundaryNodes]=make_quad_mesh(xRange, yRange, Nelx, Nely, xi)
% MAKE_QUAD_MESH  Build a 2D quadrilateral spectral-element mesh.
%
%   [X, Y, conn, boundaryNodes] = make_quad_mesh(xRange, yRange, Nelx, Nely, xi)
%
%   Inputs:
%     xRange        : [xmin, xmax], domain bounds in x
%     yRange        : [ymin, ymax], domain bounds in y
%     Nelx          : number of elements in x direction
%     Nely          : number of elements in y direction
%     xi            : 1D local node coordinates on the reference
%                     element [-1, 1] (p+1 nodes)
%
%   Outputs:
%     X             : global nodal x-coordinates (Ng x 1)
%     Y             : global nodal y-coordinates (Ng x 1)
%     conn          : connectivity matrix (Ne x (p+1)^2);
%                     row e lists global node indices of element e
%     boundaryNodes : global indices of nodes on the domain boundary
%
%   The mesh consists of Nelx x Nely quadrilateral elements, each using
%   a degree-p polynomial with (p+1) x (p+1) nodes.

% Ensure xi is a column vector
xi=xi(:);
% Polynomial degree and number of local nodes per direction
p=numel(xi)-1;
n=p+1;
% Total number of global nodes and elements
Nx = Nelx*p + 1;
Ny = Nely*p + 1;
% Total number of global nodes and elements
Ng = Nx*Ny;
Ne = Nelx*Nely;
% Preallocate global coordinates
X = zeros(Ng, 1);
Y = zeros(Ng, 1);
% Preallocate connectivity matrix: (p+1)^2 local nodes per element
conn = zeros(Ne, n*n);
idGrid = reshape(1:Ng, Nx, Ny);
% Corner grid coordinates of the macro-elements
xv = linspace(xRange(1), xRange(2), Nelx+1);
yv = linspace(yRange(1), yRange(2), Nely+1);
% 2D grid of element corners; column-major ordering matches idGrid
[VX, VY] = ndgrid(xv, yv);
% Tensor-product local node coordinates on the reference element
[XI, ETA] = ndgrid(xi, xi);
% Bilinear shape functions for mapping the reference square to
% each physical element (4 corner nodes: LL, LR, UR, UL)
H1 = 0.25 * (1-XI) .* (1-ETA);
H2 = 0.25 * (1+XI) .* (1-ETA);
H3 = 0.25 * (1+XI) .* (1+ETA);
H4 = 0.25 * (1-XI) .* (1+ETA);
% Loop over elements
for ey = 1:Nely
    for ex = 1:Nelx
        % Global element index
        e = (ey-1)*Nelx + ex;
        % Corner coordinates of the current element
        % (lower-left, lower-right, upper-right, upper-left)
        xc = [VX(ex,   ey), ...
              VX(ex+1, ey), ...
              VX(ex+1, ey+1), ...
              VX(ex,   ey+1)];
        yc = [VY(ex,   ey), ...
              VY(ex+1, ey), ...
              VY(ex+1, ey+1), ...
              VY(ex,   ey+1)];
        % Physical coordinates of local nodes via bilinear mapping
        xe = H1*xc(1) + H2*xc(2) + H3*xc(3) + H4*xc(4);
        ye = H1*yc(1) + H2*yc(2) + H3*yc(3) + H4*yc(4);
        % Grid indices of the local nodes in the global node array
        gx = (ex-1)*p + (1:n);
        gy = (ey-1)*p + (1:n);
        % Global node indices of this element
        localIds = idGrid(gx, gy);
        idx = localIds(:);
        % Store connectivity and physical coordinates
        conn(e,:) = idx.';
        X(idx) = xe(:);
        Y(idx) = ye(:);
    end
end
% Collect boundary node indices from all four edges (remove duplicates)
boundaryNodes = unique([ ...
    idGrid(1,:).'; ...
    idGrid(end,:).'; ...
    idGrid(:,1); ...
    idGrid(:,end)]);
end