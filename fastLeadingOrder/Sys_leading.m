function [out] = Sys_leading(unknowns, param, data)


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

phi1_prime =unknowns(1: N);
phi2_prime = unknowns(N+1:2*N);
u2 = unknowns(2*N+1:end);

data.phi1_prime = phi1_prime;
data.phi2_prime = phi2_prime;
data.u2 = u2;


%out(1:N) = (x_prime.^2+y_prime.^2) - 1;

out = ones(2*N+M,1);

%Solving for phi1

out(1:N) = pi*(phi1_prime-gamma) - get_I1_leading(S,gamma,lam,x,phi1_prime);


%Solving for phi2_prime using phi1_pr
out(N+1:2*N) = pi*(phi2_prime - 1) -get_I2_leading(S,X,x,phi2_prime,Bx,B_primex,u2);
%out(N+1) = phi2_prime(1) -1; %setting the left hand side to correct bounadry condition


out(2*N+1:end) = pi*(u2 - 1) -get_I3_leading_removal(param,data);

%set boundary condtions

end

