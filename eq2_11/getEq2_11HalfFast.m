function [out] = getEq2_11HalfFast(param,data)
%Solves Eq2_11 as a linear system (w-B)u=I

%unpack data
N = param.N;
x = data.x;
y = data.y;
y_prime = data.y_prime;
x_prime = data.x_prime;



    
%unpack param
S = param.S;
gam = param.gamma;

%Get values at the mid points 
xhalf = 1/2*(x(1:end-1)+x(2:end));
xhalfPrime = 1/2*(x_prime(1:end-1)+x_prime(2:end));
yhalf = 1/2*(y(1:end-1)+y(2:end));



%Making the w matrix
d = [1;pi/2*ones(N-1,1).*xhalfPrime];
W = diag(d(1:end));
W = W + diag(d(2:end),-1);
W(1,1) = 1;

%weights need for trapezium rule
weights = zeros(N,1);
weights(1) = (S(2) - S(1))/2;
weights(N) = (S(N)-S(N-1))/2;
weights(2:end-1) = (S(3:end)-S(1:end-2))/2;

%Constructing martix Beta
Alpha = zeros(N);
Beta = zeros(N);
for j=2:N
    f11 = ones(N,1);
   
    g11 = -y + yhalf(j-1);
    g12 = x - xhalf(j-1);
    
    Beta(j,:) = ((weights.*(f11.*g11))./(g11.^2+g12.^2))';

    g21 = y + yhalf(j-1)-2*(param.lam+1);
 
    Alpha(j,:) =  ((weights.*(f11.*g21))./(g12.^2+g21.^2))';

    
end


%Making vector I
I1 = zeros(N,1);
I2 = zeros(N,1);


for j = 2:N
    f11 = -gam*y_prime;
    f12 = -gam*x_prime;

    g11 = x - xhalf(j-1);
    g12 = -y + yhalf(j-1);

    I1(j) = getInts(f11,f12,g11,g12,S);

    g22  = y + yhalf(j-1)-2*(param.lam+1);
    
    I2(j) = getInts(f11,f12,g11,g22,S);

    
end
 
 I = I1 - I2 + pi*param.gamma;


%Solving for u2
temp = ((W-(Beta-Alpha))\I);
% out = temp;


out = zeros(param.N,1);
out(2:end) = 1/2*(temp(1:end-1)+temp(2:end));
out(1) = param.gamma;



end
