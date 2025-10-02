function [out] = I1(N,S,gamma,lam,y,y_prime,x,x_prime,phi1_prime,x_hat,y_hat)
%Calculates Intagrals fo eq 2.11 with no half mesh points correction

    J1 = ((phi1_prime-gamma*x_prime) .* (-y_hat + y) - gamma*y_prime.*(x - x_hat))...
        ./((x-x_hat).^2+(y-y_hat).^2);
    

    J2 = ((phi1_prime-gamma*x_prime) .* (Y(lam,y_hat) + Y(lam,y)) - gamma*y_prime.*(x - x_hat))...
        ./((x-x_hat).^2+(Y(lam,y)+Y(lam,y_hat)).^2);

    out =  trapz(S,J1) - trapz(S,J2);

end

function [out] = Y(lam,y)
    out = y-lam-1;
end
