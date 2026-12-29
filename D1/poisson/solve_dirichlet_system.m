function U = solve_dirichlet_system(K, F, bc, bc_values)
F = F(:);% Reshape into a column vector
bc = bc(:);
bc_values = bc_values(:);

Ng = length(F);% Total number of nodes
if length(bc) ~= length(bc_values)
    error('The number of boundary nodes must equal the number of boundary values');
end

% Remove known nodes
unknown = setdiff((1:Ng)', bc);

% Create solution vector and set known boundary values
U = zeros(Ng, 1);
U(bc) = bc_values;

%solve U
U(unknown) = K(unknown, unknown) \ (F(unknown) - K(unknown, bc) * U(bc));

end