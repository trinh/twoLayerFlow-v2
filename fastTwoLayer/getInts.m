function [out] = getInts(f1,f2,g1,g2,M)
%Solves the integrals of the form (f1*g1+f2*g2)/(g1^2+g2^2) using the
%trapezim rule.

I = (f1.*g1 + f2.*g2)./(g1.^2+g2.^2);
for k = 1:length(I)
    if isnan(I(k))
        I(k)=0;
    end
end


out = trapz(M,I);

end

