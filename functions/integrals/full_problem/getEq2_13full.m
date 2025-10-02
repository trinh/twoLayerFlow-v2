function [out] = getEq2_13full(param,data)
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
u2 = data.u2;
    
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

for count=1:length(u2)

    H1 = ((phi2_prime-x_prime).*(y-Bx(count)) +y_prime.*(x-X(count)))...
        ./((x-X(count)).^2+(y-Bx(count)).^2);

    H2_1 = ((Bprimex-Bprimex(count)) .* (X-X(count)) + (Bx-Bx(count)).*(u2.*(1+Bprimex.^2)-u2(count)*(1+Bprimex(count).^2)))...
        ./((X-X(count)).^2+(Bx-Bx(count)).^2);

    %Checking H2_1 for nan then setting them to zero
    for k = 1:length(H2_1)
        if isnan(H2_1(k))
            H2_1(k)=0;
        end
    end

   F = @(count,sig) Bprimex(count) + (u2(count).*(1+Bprimex(count).^2)-1).*(B(sig)-Bx(count))./(sig - X(count));
   G = @(count,sig) (1 + ((B(sig) - Bx(count)) ./ (sig -X(count))).^2);
   X_est = @(sig) X_est1(X,sig);

   %getIntCp evalutes cauchy princple value integrals with the form F/G*(1/(x-s))
   H2_2 = getIntCp(F,G,X_est,X(count),X,count,specialPoints);

   out(count) =  trapz(S,H1) - trapz(X,H2_1) + H2_2;

   out(count) = pi*(u2(count)-1) - out(count);
    
end
end

function[out] = X_est1(X,point)
    out = interp1(X,X,point,'pchip');
end

