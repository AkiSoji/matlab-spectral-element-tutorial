function[X,conn] = init_global_data(edges, xi)
xi=xi(:);% Reshape into a column vector
p=numel(xi)-1;% Polynomial degree equals the number of nodes minus one
Ne=numel(edges)-1;% Number of elements
Ng=Ne*p+1;% Total number of nodes
X=zeros(Ng,1);% Initialize global nodal coordinates
conn=zeros(Ne,p+1);% Global indices of local nodes in each element
for e=1:Ne
    % Assign values to X and conn
    a=edges(e);
    b=edges(e+1);
    J=(b-a)/2;
    xe=(a+b)/2+J*xi;
    idx=(e-1)*p+(1:p+1);
    conn(e,:)=idx;
    X(idx)=xe;
end
end