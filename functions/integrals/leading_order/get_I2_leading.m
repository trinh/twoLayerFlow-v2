function [out] = get_I2_leading(S,X,x,phi2_prime,Bx,Bprimex,u2)

out = zeros(length(phi2_prime),1);

for count=1:length(phi2_prime)

G2 = ((Bprimex) .* (X-x(count)) +(Bx-1).*(u2.*(1+Bprimex.^2)-1))...
        ./((X-x(count)).^2+(Bx-1).^2);

%     for k = 1:length(I2)
%         if isnan(J1(k))
%             J1(k)=0;
%         end
%         if isnan(I2(k))
%             I2(k)=0;
%         end
%     end

    out(count) =  -trapz(X,G2);
end
    %keyboard
end


