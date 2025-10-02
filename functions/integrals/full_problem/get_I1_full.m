function [out] = get_I1_full(N, S ,gamma, lam, y, y_prime, x, x_prime, phi1_prime)



out = zeros(length(phi1_prime),1);



for count=1:length(phi1_prime)

    I2 = ((phi1_prime-gamma*x_prime) .* (Y(lam,y(count)) + Y(lam,y)) - gamma*y_prime.*(x - x(count)))...
        ./((x-x(count)).^2+(Y(lam,y)+Y(lam,y(count))).^2);

    I1_1 = ((phi1_prime-gamma*x_prime-phi1_prime(count) + gamma*x_prime(count)) .* (y(count)-y) ...
        - gamma*((y_prime-y_prime(count)).*(x - x(count))))...
        ./((x-x(count)).^2+(y-y(count)).^2);

    I1_1(count) = 0; %due to machine precison I1_1=e-22/0 which is get evaluated as inf

    for k = 1:length(I1_1)
        if isnan(I1_1(k))
            I1_1(k)=0;
        end
    end
    y_est = @(sigm) y_est1(S,y,sigm);
    x_est = @(sigm) x_est1(S,x,sigm);

    F = @(count,sigm) -gamma*y_prime(count) + (phi1_prime(count)-gamma*x_prime(count)).*((y(count)-y_est(sigm))./(x_est(sigm)-x(count)));

    G = @(count,sigm) (1 +(((y_est(sigm) -y(count)))./(x_est(sigm)-x(count))).^2);

    I1_2 = get_int_cp(F,G,x_est,S(count),x,count, [S(1) S(count) S(end)]);
    
    

    out(count) = pi*(x_prime(count)*phi1_prime(count)-gamma) - trapz(S,I1_1) + trapz(S,I2) - I1_2;
    
end


end

function [out] = Y(lam,y)
    out = y-lam-1;
end

function[out] = y_est1(S,y,point)
    out = interp1(S,y,point,'pchip');
end

function[out] = x_est1(S,x,point)
    out = interp1(S,x,point,'pchip');
end



