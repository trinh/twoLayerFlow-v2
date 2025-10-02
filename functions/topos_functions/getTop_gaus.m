function[out] = getTop_gaus(x,top_h,top_w)

out = top_h*exp(-(x/top_w).^2);


% out = zeros(length(x),1);
%     for j=linspace(1,length(x),length(x))
%         if x(j)>=-top_w && x(j)<=top_w
%         out(j) = top_h*(1 + cos(pi*x(j)/top_w))/2;
%         end
%     end
    
% out = top_h*sech(x/top_w).^2;

end