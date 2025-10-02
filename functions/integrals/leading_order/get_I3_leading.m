    function [out] = get_I3_leading(S,X,x,phi2_prime,Bx,Bprimex,B,u2)

out = zeros(length(u2)-1,1);

Xhalf = 1/2*(X(1:end-1) + X(2:end));
%u2half = interp1(X,u2,Xhalf,'spline');

for count=1:length(u2)-1
H1 = ((phi2_prime-1).*(1-B(Xhalf(count))) )...
    ./((x-Xhalf(count)).^2+(1-B(Xhalf(count))).^2);
H2 = ((Bprimex) .* (X-Xhalf(count)) +(Bx-B(Xhalf(count))).*(u2.*(1+Bprimex.^2)-1))...
        ./((X-Xhalf(count)).^2+(Bx-B(Xhalf(count))).^2);

%     for k = 1:length(I2)
%         if isnan(J1(k))
%             J1(k)=0;
%         end
%         if isnan(I2(k))
%             I2(k)=0;
%         end
%     end

    out(count) =  trapz(S,H1) - trapz(X,H2);
end
    %keyboard
end


