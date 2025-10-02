function[out] = getTopDeriv_sech(x,top_h,top_w)
% TOP_PRIME DOES X Y Z
% 
out = -2*top_h/top_w*tanh(2*x/top_w).*sech(2*x/top_w);



%out = -top_h/top_w*2*sech(x).^2.*tanh(x);
end