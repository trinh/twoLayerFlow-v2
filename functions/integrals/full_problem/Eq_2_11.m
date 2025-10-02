function [out] = Eq_2_11(param,data)

N = param.N;
S = param.S;
gamma = param.gamma;
lam = param.lam;

x = data.x;
y = data.y;
y_prime = data.y_prime;
x_prime = data.x_prime;
phi1_prime = data.phi1_prime;





out = zeros(N,1);

Sm = 1/2*(S(1:end-1) + S(2:end));
xhalf = interp1(S,x,Sm,'linear');
yhalf = interp1(S,y,Sm,'linear');
xhalf_prime = interp1(S,x_prime,Sm,'linear');
phi1half_prime = interp1(S,phi1_prime,Sm,'linear');


out(1) = phi1_prime(1) - gamma;

for j = linspace(2,N,N-1)
    I1 = ((phi1_prime-gamma*x_prime) .* (-yhalf(j-1) + y) - gamma*y_prime.*(x - xhalf(j-1)))...
        ./((x-xhalf(j-1)).^2+(y-yhalf(j-1)).^2);

    I2 = ((phi1_prime-gamma*x_prime) .* (Y(lam,yhalf(j-1)) + Y(lam,y)) - gamma*y_prime.*(x - xhalf(j-1)))...
        ./((x-xhalf(j-1)).^2+(Y(lam,y)+Y(lam,yhalf(j-1))).^2);

    out(j) = pi*(xhalf_prime(j-1)*phi1half_prime(j-1)-gamma) - trapz(S,I1) + trapz(S,I2);
end


end

function [out] = Y(lam,y)
    out = y-lam-1;
end

