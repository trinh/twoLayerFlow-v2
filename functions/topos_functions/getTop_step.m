function[out] = getTop_step(x,top_h,top_w)

out = zeros(size(x));
    for n= 1:size(x,1)
        for m = 1:size(x,2)
            if x(n,m)>=-top_w && x(n,m)<=top_w
                out(n,m) = top_h*(x(n,m)/(2*top_w));
            elseif top_w<x(n,m)
                out(n,m) = top_h/2;
            else
                out(n,m) =  -top_h/2;
            end
        end
    end
    
end
