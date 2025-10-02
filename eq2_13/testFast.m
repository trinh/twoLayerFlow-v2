function [out] = testFast(param,data)
    
    delttol = 1e-3;
    inttol = 1e-8;
    
    %Solves Eq2_13 as a linear system (w-B)u=I
    
    %unpack data
    x = data.x;
    y = data.y;
    y_prime = data.y_prime;
    x_prime = data.x_prime;
    phi2_prime = data.phi2_prime;
    u2 = data.u2;
    
    
    %unpack param
    S = param.S;
    X = param.X;
    B = param.B;
    Bprime = param.B_prime;
    Bx = param.Bx;
    Bprimex = param.B_primex;
    
    
    weights = zeros(param.M,1);
    weights(1) = (X(2) - X(1))/2;
    weights(param.M) = (X(param.M)-X(param.M-1))/2;
    weights(2:end-1) = (X(3:end)-X(1:end-2))/2;
    
    I62 = zeros(param.M,1);
    % for j = 1:param.M
    %     for i=1:param.M-1
    %         f22 = u(i)*(1+Bprimex(i)^2)-u(j)*(1+Bprimex(j)^2);
    %
    %         g12 = X(i) - X(j);
    %         g22 = Bx(i) - Bx(j);
    %
    %         a = 1/2 * (X(i+1)-X(i)) * (f22*g22/(g12^2+g22^2));
    %         if isnan(a)
    %             a=0;
    %         end
    %
    %         f22 = u(i+1)*(1+Bprimex(i+1)^2)-u(j)*(1+Bprimex(j)^2);
    %
    %         g12 = X(i+1) - X(j);
    %         g22 = Bx(i+1) - Bx(j);
    %
    %         b = 1/2 * (X(i+1)-X(i)) * (f22*g22/(g12^2+g22^2));
    %         if isnan(b)
    %             b=0;
    %         end
    %
    % %         a = 1/2 * (X(i+1)-X(i)) * ((B(X(i))-B(X(j))) * ((1+Bprime(X(i))^2)*u(i) - (1+Bprime(X(j))^2)*u(j))/...
    % %             ((X(i)-X(j))^2 + (B(X(i))-B(X(j)))^2)...
    % %             +(B(X(i+1))-B(X(j))) * ((1+Bprime(X(i+1))^2)*u(i+1) - (1+Bprime(X(j))^2)*u(j))/...
    % %             ((X(i+1)-X(j))^2 + (B(X(i+1))-B(X(j)))^2));
    % %         if isnan(a)
    % %             a=0;
    % %         end
    %         I3(j) = I3(j) + a + b;
    %     end
    %      I3(j) = I3(j) + u(j)*(1+Bprime(X(j))^2)*corr1(X(j),param);
    % end  
    
    a = zeros(param.M);
    for j=1:param.M
        f22 = (1+Bprimex.^2);
       
        g12 = X - X(j);
        g22 = Bx - Bx(j);
        
        a(j,:) = (weights.*((f22.*(g22))./(g12.^2+g22.^2)))';
 
        %Getting diag elements
        b1 = -(weights.*((f22(j).*(g22))./(g12.^2+g22.^2)))';
        b1(1,j) = (1+Bprime(X(j))^2)*corr1(X(j),param);
        a(j,j) = sum(b1);
        
    end
    
    I62 = a*u2;
    
    %Making
    
    %Making vector I
    
    I = zeros(param.M,1);
    I5 = zeros(param.M,1);
    I61 = zeros(param.M,1);
    
    f11 = phi2_prime-x_prime;
    f21= y_prime;
    
    % f12 = Bprimex;
    % f22 = -ones(param.M,1);
    
    % G11 = [];
    % G21 = [];
    
    for j = 1:param.M
        
        g11 = y - B(X(j));
        g21 = x - X(j);
        
        %     G11 = [G11,g11];
        %     G21 = [G21,g21];
        %
        %     g12 = X - X(j);
        %     g22 = Bx - B(X(j));
        
        I5(j) = getInts(f11,f21,g11,g21,S);
        I61(j) = corr2(X(j),j,param,data);
    end
    I = I5;
    
    out = I-(I61+I62);
    %disp(['Test value = ', num2str(out)]);
    
    
    function [out] = corr1(xstar,param)
        B = param.B;
        L_left = param.L_left;
        L_right = param.L_right;
        
        delta = delttol;
        tol  = inttol;
        int = @(z) (B(z)-B(xstar))./((z-xstar).^2 + (B(z)-B(xstar)).^2);
        out = integral(int,L_left,xstar-delta,'RelTol',tol,'AbsTol',tol);
        out = out + integral(int,xstar+delta,L_right,'RelTol',tol,'AbsTol',tol);
    end
    
    function [out] =corr2(Xstar,j,param,data)
        B = param.B;
        Bprime = param.B_prime;
        u2 = data.u2;
        L_left = param.L_left;
        L_right = param.L_right;
        
        delta = delttol;
        tol = inttol; 
        
        int = @(z) (Bprime(z).*(z-Xstar) + (B(z)-B(Xstar)).*(-1))./((z-Xstar).^2+(B(z)-B(Xstar)).^2);
        out = integral(int,L_left,Xstar-delta,'RelTol',tol,'AbsTol',tol);
        out = out + integral(int,Xstar+delta,L_right,'RelTol',tol,'AbsTol',tol);
    end
    
end