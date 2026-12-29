function[K, F] = assemble_global_system(X, conn, D, w, f)
X=X(:);% Reshape into a column vector
w=w(:);
Ng = length(X);% Total number of nodes
Ne = size(conn, 1);% Number of elements
K = zeros(Ng, Ng);
F = zeros(Ng, 1);
W = diag(w);
for e=1:Ne
    % Assign values to K and F
    idx=conn(e,:);
    xe=X(idx);
    J = (xe(end) - xe(1)) / 2;
    Ke = (D' * W * D) / J;
    fxe=f(xe);% Reshape into a column vector
    fxe=fxe(:);
    Fe = J * w .* fxe;
    K(idx, idx) = K(idx, idx) + Ke;
    F(idx) = F(idx) + Fe;
end
end