function[D] = lagrange_diff_matrix(xi)
xi=xi(:);%reshape into a colume vector
n=length(xi);
lambda=zeros(n,1);%initialize lambda,the barycentric interpolation weights
D=zeros(n,n);
for j=1:n
    idx=[1:j-1,j+1:n];%exclude j
    lambda(j)=(prod(xi(j)-xi(idx)))^-1;
end
for i=1:n
    for j=1:n
        if i~=j%for non-diagonal entries
            D(i,j)=lambda(j)/(lambda(i)*(xi(i)-xi(j)));
        end
    end
end
for i=1:n
    D(i,i)=-sum(D(i,:));
    %For diagonal elements:since sum(D(i,:))=0 and D(i,i) is
    %initialized to 0,set D(i,i) to the negative sum of the other
    % elements in row i
end
end
% When the polynomial degree is p, p+1 interpolation nodes are required,
% i.e., the size of xi is p+1. The basis functions have degree at most p
% at each node. D is the differentiation matrix of size (p+1) x (p+1),
% and it can only differentiate polynomials of degree up to p exactly.
%
% For p = 5, D*u^4 = 4*u^3 is exact. For higher degrees such as u^8,
% D*u^8 decomposes as D*(Q*G + R) = D*Q*G + D*R, where G is the degree-6
% polynomial vanishing at the nodes xi (G(xi) = 0), and R is the remainder
% of degree at most 5. Since D*G = 0, we have D*u^8 = D*R.
% 当多项式阶数为p时，需要的插值节点阶数为p+1，即xi的大小为p+1，
% 在每一点上的基函数的最高次为p，D矩阵是求导矩阵，大小为p+1*p+1，
% 它仅能满足最高为p次的函数的精确求导，当p=5时，能够精确积分D*u^4=4*u^3，
% 如果大于p=5，比如D*u^8则会分解为D*（QG+R）=D*QG+DR，
% 其中G是使xi节点满足为G（xi）=0的六次多项式，R为分解后的余项且次数不超过5，
% 由于DG=0，故D*u^8=DR
