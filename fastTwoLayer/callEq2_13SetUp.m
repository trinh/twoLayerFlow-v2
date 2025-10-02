function [param] = callEq2_13SetUp(param)



    param.corrInt1 = zeros(param.M,1);
    for i=[1:param.M]
        param.corrInt1(i) = corr1(param.X(i),param);
    end

    param.corrInt2 = zeros(param.M,1);
    for i=[1:param.M]
        param.corrInt2(i) = corr2(param.X(i),param);
    end


    function [out] = corr1(xstar,param)
        B = param.B;
        L_left = param.L_left;
        L_right = param.L_right;
        
        delta = param.delttol;
        tol  = param.inttol;
        int = @(z) (B(z)-B(xstar))./((z-xstar).^2 + (B(z)-B(xstar)).^2);
        out = integral(int,L_left,xstar-delta,'RelTol',tol,'AbsTol',tol);
        out = out + integral(int,xstar+delta,L_right,'RelTol',tol,'AbsTol',tol);
    end
    
    function [out] =corr2(Xstar,param)
        B = param.B;
        Bprime = param.B_prime;
        L_left = param.L_left;
        L_right = param.L_right;
        
        delta = param.delttol;
        tol = param.inttol; 
        
        int = @(z) (Bprime(z).*(z-Xstar) + (B(z)-B(Xstar)).*(-1))./((z-Xstar).^2+(B(z)-B(Xstar)).^2);
        out = integral(int,L_left,Xstar-delta,'RelTol',tol,'AbsTol',tol);
        out = out + integral(int,Xstar+delta,L_right,'RelTol',tol,'AbsTol',tol);
    end
end

