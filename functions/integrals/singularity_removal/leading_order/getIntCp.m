function [out] = getIntCp(F,G,X_est,X_count,X,count,sing)
%---------------------------------------------------------------------------
%A function for solveing Cauchy princlpe value integral of the for
%F(x,s)/G(s,x) * 1/(x-s)
%---------------------------------------------------------------------------

%F --- function of x,s
%G ---  function of x,s
%s --- point we evaluating the integral at
%sing --- vector containg points where B'(x) is not continues
%r --- vector containg R0 and R1 the range of intergration

eps = 1e-8; 
tol  = 1e-10;

%keyboard

int = @(sig) 1./(X_est(sig)-X(count)) .* (F(count,sig)./G(count,sig));


%out = integral(int ,r(1),sing(1));
out = 0;

for m = 2:length(sing)
    
    if sing(m-1)<=X_count && X_count<=sing(m)
        if sing(m-1) ~= X_count
            out = out + integral(int,sing(m-1),X_count-eps,'RelTol',tol,'AbsTol',tol);
        end
        if sing(m) ~= X_count
            out = out + integral(int,X_count+eps ,sing(m),'RelTol',tol,'AbsTol',tol);
        end
    else
        out = out + integral(int,sing(m-1),sing(m),'RelTol',tol,'AbsTol',tol);
    end
end

%out = out + integral(int,sing(1),sing(2));
%keyboard

end

