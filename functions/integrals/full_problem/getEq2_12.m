function[out] = getEq2_12(param,data)
%Function for solving equation 2.12 in Forbes 93 at mid points on the
%top mesh
%Out is a vector of length n.
%Out(1) = yPrime(1) 
%Out(:) should evaluate to zero when equation is solved.

%Unpack data
x = data.x;
y = data.y;
y_prime = data.y_prime;
x_prime = data.x_prime;
phi2_prime = data.phi2_prime;
u2 = data.u2;

%Unpack param
N = param.N;
S = param.S;
X = param.X;
B = param.B;
B_prime = param.B_prime;

out = zeros(N,1);

%Get values at the mid points 
Sm = 1/2*(S(1:end-1) + S(2:end));
xm = interp1(S,x,Sm,'linear');
ym = interp1(S,y,Sm,'linear');
ypm = interp1(S,y_prime,Sm,'linear');
xpm = interp1(S,x_prime,Sm,'linear');
phi2pm = interp1(S,phi2_prime,Sm, 'linear');


% Evaluation of integrals at midpoints and integrating over main points
%   Yield (M - 1) values
for j = 1:N-1
    G1 = ((phi2_prime-x_prime) .* (y-ym(j)) + y_prime .* (x-xm(j)))...
        ./((x-xm(j)).^2 + (y-ym(j)).^2);

    G2 = (B_prime(X).*(X-xm(j)) + (B(X)-ym(j)).*(-1 + u2.*(1+B_prime(X).^2)))...
        ./((X-xm(j)).^2+(B(X)- ym(j)).^2);
    
     out(j) = pi*(xpm(j)*phi2pm(j)-1) -  trapz(S,G1) + trapz(X,G2);
end

% Mth equation specifies upstream value of y'
out(N) = y_prime(1);

end

