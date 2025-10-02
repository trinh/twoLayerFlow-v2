function [out] = lag_pol_interp(x,xn,yn,n)

x = x(:); xn =xn(:); yn = yn(:); 

out = zeros(length(x),1);

for j = 1:length(x)

    M = zeros(n,n);

    for mi=1:n
        for mj=1:mi
            M(mi,mj)=1;
            for l = 1:mj-1
                M(mi,mj) = M(mi,mj)*(xn(mj)-xn(l));
            end
        end
    end

end
M
end

