function newParam = setupGeometryStep(param)


% N = 1000;
% n_l = (L_right-L_left)/N;
% M_out = 300;
% M_in = 200;

param.S = linspace(param.L_left,param.L_right,param.N)';
param.n_l = param.S(2) - param.S(1);

param.X = zeros(2*param.M_out+param.M_in,1);



param.X(1:param.M_out,1)=linspace(param.L_left,-2,param.M_out);
param.X(param.M_out:param.M_out+param.M_in,1)=linspace(-2,2,param.M_in+1);
param.X(param.M_out+param.M_in:2*param.M_out+param.M_in,1)=linspace(2,param.L_right,param.M_out+1);
%X = linspace(L_left,L_right,M)';

param.xhalf = 1/2*(param.X(1:end-1) + param.X(2:end));




param.H1 = 1;
param.H2 = 1;
param.lam = param.H1/param.H2;


param.Bx = getTop_step(param.X,param.top_H,param.top_w);

param.B = @(z) getTop_step(z,param.top_H,param.top_w);

param.B_primex = getTopDeriv_step(param.X,param.top_H,param.top_w);

param.B_prime = @(z) getTopDeriv_step(z,param.top_H,param.top_w);

param.specialPoints = [param.L_left ,param.top_w,param.top_w, param.L_right]; %vector containg points at which topology changes

newParam = param;
