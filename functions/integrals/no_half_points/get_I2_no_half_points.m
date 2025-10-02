function [out] = get_I2_no_half_points(N,S,X,y,y_prime,x,x_prime,phi2_prime,u2,B,B_prime,x_hat,y_hat)
%Calculates Intagrals fo eq 2.12 with no half mesh points correction
    

    G1 = ((phi2_prime-x_prime) .* (y-y_hat) + y_prime .* (x-x_hat))...
            ./((x-x_hat).^2 + (y-y_hat).^2);
    G2 = (B_prime.*(X-x_hat) + (B-y_hat).*(-1 + u2.*(1+B_prime.^2)))...
            ./((X-x_hat).^2+(B- y_hat).^2);
         

    out =  trapz(S,G1) - trapz(X,G2);
end

