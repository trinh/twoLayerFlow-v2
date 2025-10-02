function [out] = sysLeadingFast(unknowns, param, data)


%unpack parmas

D = param.D;
F = param.F;
Bx = param.Bx;
B_primex = param.B_primex;
B = param.B;
N = param.N;
M = param.M;
S = param.S;
X = param.X;
gamma = param.gamma;
lam = param.lam;

%unpack data
x = data.x;


%unpack unknowns


phi2_prime = unknowns(1:N);


data.phi1_prime = ones(N,1);
data.phi2_prime = phi2_prime;
data.u2 = getEq2_13LeadingFast(param,data);


%out(1:N) = (x_prime.^2+y_prime.^2) - 1;

out = ones(N,1);

%Solving for phi2_prime using phi1_pr
out(1:N) = pi*(phi2_prime - 1) - get_I2_leading(S,X,x,data.phi2_prime,Bx,B_primex,data.u2);


end

