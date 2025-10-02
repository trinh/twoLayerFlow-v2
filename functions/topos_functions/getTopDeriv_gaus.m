function[out] = getTopDeriv_gaus(x,top_h,top_w)
% TOP_PRIME DOES X Y Z
% 
out = -2*top_h*x./top_w.*exp(-(x/top_w).^2);



%out = -top_h/top_w*2*sech(x).^2.*tanh(x);
end