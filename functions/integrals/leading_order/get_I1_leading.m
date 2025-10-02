function [out] = get_I1_leading(S,gamma,lam,x,phi1_prime)

out = zeros(length(phi1_prime),1);

for count=1:length(phi1_prime)
J2 = (phi1_prime-gamma) .* (-2*lam)...
        ./((x-x(count)).^2+4*lam^2);

%     for k = 1:length(I2)
%         if isnan(J1(k))
%             J1(k)=0;
%         end
%         if isnan(I2(k))
%             I2(k)=0;
%         end
%     end

    out(count) =  -trapz(S,J2);
end
    %keyboard
end


