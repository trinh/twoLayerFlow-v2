function [out] = getEq2_13HalfNew(param,data)

%Solves Eq2_13 on half points as a linear system (w-B)u=I

%unpack data
x = data.x;
y = data.y;
y_prime = data.y_prime;
x_prime = data.x_prime;
phi2_prime = data.phi2_prime;

    
%unpack param
S = param.S;
X = param.X;
B = param.B;
Bprime = param.B_prime;
Bx = param.Bx;
Bprimex = param.B_primex;

%Get values at the mid points 
Sm = 1/2*(S(1:end-1) + S(2:end));
xm = interp1(S,x,Sm,'linear');
ym = interp1(S,y,Sm,'linear');
Xm = 1/2*(X(1:end-1) + X(2:end));



%Making the w matrix
d = pi/2*ones(param.M,1);
W = diag(d);
W = W +diag(d(2:end),-1);
W(1,1) = 1;
%Making matrix Beata
Beta = zeros(param.M,param.M);

weights = zeros(param.M,1);
weights(1) = (X(2) - X(1))/2;
weights(param.M) = (X(param.M)-X(param.M-1))/2;
weights(2:end-1) = (X(3:end)-X(1:end-2))/2;

for j=1:param.M-1
    Beta(j+1,:)= weights.*(1+Bprime(X(j)).^2).*(Bx-B(Xm(j)))./ ...
        ( (X-Xm(j)).^2+(Bx-B(Xm(j))).^2 );
end

%Making vector I

I = zeros(param.M,1);
I5 = zeros(param.M,1);
I61 = zeros(param.M,1);

I(1) = 1;

f11 = phi2_prime-x_prime;
f21= y_prime;

f12 = Bprimex;
f22 = -ones(param.M,1);

G11 = [];
G21 = [];

for j = 1:param.M-1

    g11 = y - B(Xm(j));
    g21 = x - Xm(j);
    
    G11 = [G11,g11];
    G21 = [G21,g21];

    g12 = X - Xm(j);
    g22 = Bx - B(Xm(j));
    
    I5(j+1) = getInts(f11,f21,g11,g21,S)+pi;
    I61(j+1) = getInts(f12,f22,g12,g22,X);
end
I = I5 - I61;

temp = ((W+Beta)\I);
out = ones(param.M,1);

out(2:param.M) = (temp(1:end-1)+temp(2:end))/2;



end

