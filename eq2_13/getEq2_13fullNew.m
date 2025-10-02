function [out] = getEq2_13fullNew(param,data,U2)
%Function for solving equation 2.13 in Forbes 93 on full mesh with
%singularity removal.
%Out is a vector of length n.
%Out(:) should evaluate to zero when equation is solved.


%unpack data
x = data.x;
y = data.y;
y_prime = data.y_prime;
x_prime = data.x_prime;
phi2_prime = data.phi2_prime;
u2 = U2;
    
%unpack param
S = param.S;
X = param.X;
B = param.B;
Bx = param.Bx;
Bprimex = param.B_primex;


%Special points is vector containing important point including the end
%points and location of discontinuties
specialPoints = param.specialPoints;

out = zeros(length(u2),1);

f11 = phi2_prime-x_prime;
f21= y_prime;


for count=1:length(u2)

    f12 = (Bprimex-Bprimex(count));
    f22 = u2.*(1+Bprimex.^2)-u2(count)*(1+Bprimex(count)^2);
    
    g11 = y - Bx(count);
    g21 = x - X(count);

    g12 = X - X(count);
    g22 = Bx - Bx(count);

    I5 = getInts(f11,f21,g11,g21,S);
    I61 = getInts(f12,f22,g12,g22,X);


   F = @(count,sig) Bprimex(count) + (u2(count).*(1+Bprimex(count).^2)-1).*(B(sig)-Bx(count))./(sig - X(count));
   G = @(count,sig) (1 + ((B(sig) - Bx(count)) ./ (sig -X(count))).^2);
   X_est = @(sig) X_est1(X,sig);

   %getIntCp evalutes cauchy princple value integrals with the form F/G*(1/(x-s))
   I62 = getIntCp(F,G,X_est,X(count),X,count,specialPoints);
%    I62 = zeros(param.M,1);
%    for j=1:param.M
%        I62(j) = corr2(X(j),j,U2,param,data);
%    end


   out(count) = I5 - (I61 + I62);

   out(count) = pi*(u2(count)-1) - out(count);
    
end

end

function [out] =corr2(Xstar,j,U2,param,data)
    B = param.B;
    Bprime = param.B_prime;
    u2 = U2;
    L_left = param.L_left;
    L_right = param.L_right;

    delta = 1e-8;
    tol  = 1e-8;
    int = @(z) (Bprime(Xstar).*(z-Xstar) + (B(z)-B(Xstar)).*(u2(j).*(1+Bprime(Xstar).^2)-1))./((z-Xstar).^2+(B(z)-B(Xstar)).^2);
    out = integral(int,L_left,Xstar-delta,'RelTol',tol,'AbsTol',tol);
    out = out + integral(int,Xstar+delta,L_right,'RelTol',tol,'AbsTol',tol);
end


function[out] = X_est1(X,point)
    out = interp1(X,X,point,'pchip');
end

