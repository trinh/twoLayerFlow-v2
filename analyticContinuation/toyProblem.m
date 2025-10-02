clear 

%Script to test toy problem 1/((sig-z)^2+1)

mydat = load("tests\test2.mat");

B = mydat.param.B;
Bprime = mydat.param.B_prime;




[X,Y]=meshgrid(-4:0.01:4,-2:0.01:2);
Z = X +i*Y;
    a = 2;
%%
Z0 = chi(Z,a,Bprime,B);
%%
Z1 = -angle((a-Z-i.*(B(a)-1))./(-a-Z-i.*(B(-a)-1)));
Z2 = -angle((a-Z+i.*(B(a)-1))./(-a-Z+i.*(B(-a)-1)));
%% 

figure(1)
surf(X,Y,real(Z0),EdgeColor="none")
hold on
%surf(X,Y,real(Z1+Z2+Z3+Z4),EdgeColor="none")
hold off



figure(2)
contourf(X,Y,real(Z0),10)





function [out] =chi(z,a,Bprime,B)
myint = @(sig,z) (B(sig)-1-Bprime(sig).*(sig-z))./((sig-z).^2+(B(sig)-1).^2);
[l,h] = size(z);
out = zeros(l,h);
    for j=1:l
        for k=1:h
            out(j,k) = integral(@(sig) myint(sig,z(j,k)),-a,a);
        end
    end
end

function [out] = uInt(u,X,x)
    out = interp1(X,u,x);
end