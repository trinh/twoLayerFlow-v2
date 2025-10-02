function out = get_ode_chi(Z, chi, param, data)
% GET_ODE_CHI provides the ODE function file for chi
%   Note that since chi is an integral of phi1' and phi2' which are
%   specified directly in terms of integrals

D = param.D;

% Note the total list of AC variables is x0, y0, phi1', phi2', u2, chi
% In this problem, everything except for chi is known as either a constant
% or an explicit integral 

% phi1_hat = get_leading_phi1(Z,param,data);
% Note that phi1_hat value is always just gamma
phi1_hat = param.gamma;
phi2_hat = get_leading_phi2(Z,param,data);

% dchi/ds
out = -1i*(1-D)/(phi2_hat^2 + D*phi1_hat^2);






end

