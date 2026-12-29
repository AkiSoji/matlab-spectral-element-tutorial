function[xi,w]=gll_nodes_weights(p)
if ~(isnumeric(p) && isscalar(p) && isreal(p) && p > 0 && p == floor(p))
    error('p 必须是正整数');
end
%if p=1,print xi and w directly
if p==1
    xi=[-1;1];w=[1;1];
    return;
end
%initialize variable xi
xi = -cos(pi*(0:p)'/p);
%select only interior values(excluding endpoints -1 and 1)
xi=xi(2:p);
tol = 1e-14;
maxiter=100;
%Newton iteration
for  iter=1:maxiter
    xi_old=xi;

    P0=ones(size(xi_old));%P0=P_0(xi)
    P1=xi_old;%P1=P_1(xi)
    for k=2:p
        Pk=((2*k-1).*xi_old.*P1-(k-1).*P0)/k;
        P0=P1;P1=Pk;%P1=P_p(xi),P0=P_p-1(xi)
    end

    xi=xi_old-(xi_old.*P1-P0)./((p+1)*P1);
    if max(abs(xi-xi_old))<tol
    break;
    end
end
xi=[-1;xi;1];%the fianl xi,add the two endpoints

%calculate P_p(xi) form xi
P0=ones(size(xi));
P1=xi;
for k=2:p
    Pk=((2*k-1).*xi.*P1-(k-1).*P0)/k;
    P0=P1;P1=Pk;
end

w=2./(p*(p+1).*P1.^2);%calculate w based on P_p(xi)
end