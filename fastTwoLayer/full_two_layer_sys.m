function [out] = full_two_layer_sys(unknowns,param)
%Solves the D not equal to zero case
out = zeros(length(unknowns),1);

%Unpkaing paramters
N = param.N;
S = param.S;
D = param.D;
gamma = param.gamma;
F = param.F;
lam = param.lam;
X = param.X;
B = param.B;
B_prime = param.B_prime;
M = param.M;
Bx = param.Bx;
Bprimex = param.B_primex;

%unpack unknowns
data.y_prime = unknowns(1:N);
data.x_prime = (1-data.y_prime.^2).^(1/2);

data.y = 1 + cumtrapz(S, data.y_prime);
data.x = S(1) + cumtrapz(S, data.x_prime);

data.phi1_prime = getEq2_11FullFast(param,data);
data.phi2_prime = ((1-D*gamma^2) + 2/(F^2)*(1-D)*(1-data.y) + D*(data.phi1_prime).^2).^(1/2);

[data.u2] = getEq2_13FullFast(param,data);

out(1:N) =  getEq2_12(param,data);


end

