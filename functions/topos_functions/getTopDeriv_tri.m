function[out] = getTopDeriv_tri(x,top_h,top_w)
out = zeros(size(x));
    for n= 1:size(x,1)
        for m = 1:size(x,2)
            if x(n,m)>=-top_w && x(n,m)<0
                out(n,m) = top_h/top_w;
            elseif x(n,m)<top_w && x(n,m)>=0
                out(n,m) = -top_h/top_w;
            end
        end
    end
end


