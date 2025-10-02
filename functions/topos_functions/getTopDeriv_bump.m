function[out] = getTopDeriv_bump(x,top_h,top_w)
% TOP_PRIME DOES X Y Z
% 
% 

out = zeros(length(x),1);
for j=linspace(1,length(x),length(x))
    if x(j)>-top_w && x(j)<top_w
        out(j) = -top_h/top_w*pi*sin(pi.*x(j)/top_w)/2;
    end
end

%out = -top_h/top_w*2*sech(x).^2.*tanh(x);
end