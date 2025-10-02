function[out] = getTop_bump(x,top_h,top_w)

out = zeros(size(x));
    for n= 1:size(x,1)
        for m = 1:size(x,2)
            if x(n,m)>=-top_w && x(n,m)<=top_w
                out(n,m) = top_h*(1 + cos(pi*x(n,m)/top_w))/2;
            end
        end
    end


% out = zeros(length(x),1);
%     for j=linspace(1,length(x),length(x))
%         if x(j)>=-top_w && x(j)<=top_w
%         out(j) = top_h*(1 + cos(pi*x(j)/top_w))/2;
%         end
%     end
    
% out = top_h*sech(x/top_w).^2;

end