function [out] = getEq2_11FullFast(param,data)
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
% x = 1/2*(x(1:end-1)+x(2:end));
% x_prime = 1/2*(x_prime(1:end-1)+x_prime(2:end));
% y = 1/2*(y(1:end-1)+y(2:end));



%Making the w matrix
d = [pi*ones(N,1).*x_prime];
W = diag(d(1:end));

%weights need for trapezium rule
weights = zeros(N,1);
weights(1) = (S(2) - S(1))/2;
weights(N) = (S(N)-S(N-1))/2;
weights(2:end-1) = (S(3:end)-S(1:end-2))/2;

%Constructing martix Beta
Alpha = zeros(N);
Beta = zeros(N);
for j=1:N
    f11 = ones(N,1);
   
    g11 = -y + y(j);
    g12 = x - x(j);
    
    Beta(j,:) = ((weights.*(f11.*g11))./(g11.^2+g12.^2))';

    %Getting diag elements
    b1 = -((weights.*(f11(j).*g11))./(g11.^2+g12.^2))';
    b1(1,j) = corr1();
    Beta(j,j) = sum(b1);

    g21 = y + y(j)-2*(param.lam+1);
    Alpha(j,:) =  ((weights.*(f11.*g21))./(g12.^2+g21.^2))';

    
end


%Making vector I
I1 = zeros(N,1);
I2 = zeros(N,1);


for j = 1:N
    f11 = -gam*y_prime;
    f12 = -gam*x_prime;

    g11 = x - x(j);
    g12 = -y + y(j);

    I1(j) = getInts(f11,f12,g11,g12,S);

    g22  = y + y(j)-2*(param.lam+1);
    
    I2(j) = getInts(f11,f12,g11,g22,S);

    
end
 
 I = I1 - I2 + pi*param.gamma;


%Solving for u2


temp = ((W-(Beta-Alpha))\I);
out = temp;




function [out] = corr1()
        f12 = zeros(param.N,1);
        out = getInts(f11,f12,g11,g12,S);
    end

end
