function [out] = get_I2_full(N,S,X,y,y_prime,x,x_prime,phi2_prime,u2,B,B_prime)



out = zeros(length(phi2_prime),1);



for count=1:length(phi2_prime)

    J2 =(B_prime(X).*(X-x(count)) + (B(X)-y(count)).*(-1 + u2.*(1+B_prime(X).^2)))...
            ./((X-x(count)).^2+(B(X)- y(count)).^2);

    J1_1 = ((phi2_prime-phi2_prime(count) -(x_prime -x_prime(count))) .* (y-y(count)) ...
         +((y_prime-y_prime(count)).*(x - x(count))))...
        ./((x-x(count)).^2+(y-y(count)).^2);

    J1_1(count) = 0; %due to machine precison I1_1=e-22/0 which is get evaluated as inf

    for k = 1:length(J1_1)
        if isnan(J1_1(k))
            J1_1(k)=0;
        end
    end
    y_est = @(sigm) y_est1(S,y,sigm);
    x_est = @(sigm) x_est1(S,x,sigm);

%     F = @(count,sigm) y_prime(count) + (phi2_prime(count)-x_prime(count)).*((y_est(sigm)-y(count))./(x_est(sigm)-x(count)));
% 
%     G = @(count,sigm) (1 +(((y_est(sigm) -y(count)))./(x_est(sigm)-x(count))).^2);
% 
%     J1_2 = get_int_cp(F,G,x_est,S(count),x,count, [S(1) S(count) S(end)]);
    
    

    out(count) = pi*(x_prime(count)*phi2_prime(count)-1) - trapz(S,J1_1) + trapz(X,J2);
    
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


