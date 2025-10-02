function[out] = Eq_2_13(M,S,X,y,y_prime,x,x_prime,phi2_prime,u2,B,B_prime)
    out = zeros(M,1);
    
    Xhalf = 1/2*(X(1:end-1) + X(2:end));
    %Xhalf = 1/2*(X(1:end-1) + X(2:end));
    %u2half = 1/2*(u2(1:end-1) + u2(2:end));
    u2half = interp1(X,u2,Xhalf,'linear');

    out(1) = u2(1) - 1;
   
   for j = linspace(2,M,M-1)
        I1 = ((phi2_prime-x_prime) .* (y-B(Xhalf(j-1))) + y_prime .* (x-Xhalf(j-1)))...
            ./((x-Xhalf(j-1)).^2 + (y-B(Xhalf(j-1))).^2);

         I2 = (B_prime(X).*(X-Xhalf(j-1)) + (B(X)-B(Xhalf(j-1))) .* (-1+u2.*(1+B_prime(X).^2)))...
            ./((X-Xhalf(j-1)).^2+(B(X)- B(Xhalf(j-1))).^2);

         out(j) = pi*(u2half(j-1)-1) -  trapz(S,I1) + trapz(X,I2);
   end
   
end

