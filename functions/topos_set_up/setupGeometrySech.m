function newparam = setupGeometrySech(param)

if nargin == 0
    % Create test data
end

% N = 1000;
% n_l = (L_right-L_left)/N;
% M_out = 300;
% M_in = 200;

param.S = linspace(param.L_left,param.L_right,param.N)';
param.n_l = param.S(2) - param.S(1);

param.X = zeros(2*param.M_out+param.M_in,1);


param.X(1:param.M_out,1)=linspace(param.L_left,-2*param.top_w,param.M_out);
param.X(param.M_out:param.M_out+param.M_in,1)=linspace(-2*param.top_w,2*param.top_w,param.M_in+1);
param.X(param.M_out+param.M_in:2*param.M_out+param.M_in,1)=linspace(2*param.top_w,param.L_right,param.M_out+1);
%X = linspace(L_left,L_right,M)';

param.xhalf = 1/2*(param.X(1:end-1) + param.X(2:end));

%these are standard parma used on all runs
%DON'T CHANGE Date 26/07/2024
%param.c1 = param.c2;
%c2 = 1;
%param.gamma = param.c1/param.c2; %we want to gamma as one

% param.rho_1 = 3;
% param.rho_2 = 10;
%param.D = param.rho_1/param.rho_2;

param.H1 = 1;
param.H2 = 1;
param.lam = param.H1/param.H2;

%param.F = param.c2/(25*param.H2)^(1/2);

param.Bx = getTop_sech2(param.X,param.top_H,param.top_w);

param.B = @(z) getTop_sech2(z,param.top_H,param.top_w);

param.B_primex = getTopDeriv_sech2(param.X,param.top_H,param.top_w);

param.B_prime = @(z) getTopDeriv_sech2(z,param.top_H,param.top_w);

param.specialPoints = [param.L_left,param.L_right]; %vector containg special points whcih we need to take care whenintergrating around

newparam = param;

if nargin == 0
    % Plot test data
end

end