function[out] = getTop_tanh(x,top_h,top_w)
% TOP_PRIME DOES X Y Z
%

out = top_h/2*(tanh(2*x/top_w)+1)-top_h/2;
end