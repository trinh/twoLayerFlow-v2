function [out] = getEq2_13FullFast(param,data)
%Solves Eq2_13 as a linear system (w-B)u=I

%Setting tols for the integarl solver
delttol = 1e-3;
inttol = 1e-8;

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

%Set up correction intergarls only if they don't exist
if ~exist('param.corrInt1', 'var')
     disp('setup 1')
    param.corrInt1 = zeros(param.M,1);
    for i=[1:param.M]
        param.corrInt1(i) = corr1(X(i),param);
    end
end

if ~exist('param.corrInt2', 'var')
    disp('setup 2')
    param.corrInt2 = zeros(param.M,1);
    for i=[1:param.M]
        param.corrInt2(i) = corr2(X(i),param);
    end
end

corr1Int = param.corrInt1;
corr2Int = param.corrInt2;

%Making the w matrix
d = pi*ones(param.M,1);
W = diag(d);

%weights need for trapezium rule
weights = zeros(param.M,1);
weights(1) = (X(2) - X(1))/2;
weights(param.M) = (X(param.M)-X(param.M-1))/2;
weights(2:end-1) = (X(3:end)-X(1:end-2))/2;

%Constructing martix Beta
%-----TODO---------
%Move this into set up file as this can be pre comptuted
Beta = zeros(param.M);
for j=1:param.M
    f22 = (1+Bprimex.^2);
   
    g12 = X - X(j);
    g22 = Bx - Bx(j);
    
    Beta(j,:) = (weights.*((f22.*(g22))./(g12.^2+g22.^2)))';

    %Getting diag elements
    b1 = -(weights.*((f22(j).*(g22))./(g12.^2+g22.^2)))';
    b1(1,j) = (1+Bprime(X(j))^2)*corr1Int(j);
    Beta(j,j) = sum(b1);
    
end


%Making vector I
I5 = zeros(param.M,1);
I61 = zeros(param.M,1);

f11 = phi2_prime-x_prime;
f21= y_prime;

for j = 1:param.M

    g11 = y - B(X(j));
    g21 = x - X(j);
    
    I5(j) = getInts(f11,f21,g11,g21,S)+pi;
    I61(j) = corr2Int(j);
end
I = I5 - I61;


%Solving for u2
out = ((W+Beta)\I);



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
    
    function [out] =corr2(Xstar,param)
        B = param.B;
        Bprime = param.B_prime;
        L_left = param.L_left;
        L_right = param.L_right;
        
        delta = delttol;
        tol = inttol; 
        
        int = @(z) (Bprime(z).*(z-Xstar) + (B(z)-B(Xstar)).*(-1))./((z-Xstar).^2+(B(z)-B(Xstar)).^2);
        out = integral(int,L_left,Xstar-delta,'RelTol',tol,'AbsTol',tol);
        out = out + integral(int,Xstar+delta,L_right,'RelTol',tol,'AbsTol',tol);
    end
end
