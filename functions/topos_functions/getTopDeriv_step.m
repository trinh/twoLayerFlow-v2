function[out] = getTopDeriv_step(x,top_h,top_w)
out = zeros(size(x));
    for n= 1:size(x,1)
        for m = 1:size(x,2)
            if x(n,m)>=-top_w && x(n,m)<=top_w
                out(n,m) = top_h/(2*top_w);
            end
        end
    end

