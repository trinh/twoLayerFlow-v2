function[out] = getEq2_12new(param,data,uk)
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

%unpack uk
phi2_prime = uk;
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

f11 = (phi2_prime-x_prime);
f21 = (y_prime);

f12 = (B_prime(X));
f22 = (u2.*(1+B_prime(X).^2)-1);
% Evaluation of integrals at midpoints and integrating over main points
%   Yield (M - 1) values
for j = 1:N-1
     g11 = (y - ym(j));
     g21 = (x - xm(j));

     g12 = (X - xm(j));
     g22 = (B(X) - ym(j));

     I3 = getInts(f11,f21,g11,g21,S);
     I4 = getInts(f12,f22,g12,g22,X);
     out(j) = pi*(xpm(j)*phi2pm(j)-1) -  I3 + I4;
end

% Mth equation specifies upstream value of y'
out(N) = y_prime(1);

end

