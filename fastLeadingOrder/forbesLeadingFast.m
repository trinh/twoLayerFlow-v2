function [data,eflag,fval] = forbesLeadingFast(param,IC)

% B = @(z) top(z,top_h,top_w);
% B_prime = @(z) top_prime(z,top_h,top_w);

options = optimoptions(@fsolve,'Display','iter','MaxIterations',15,'UseParallel',true);


%sys(unknowns,N,M,S,X,gamma, lam, D, F, B, B_prime)



%At leading order the free surface is known
data.y = ones(param.N,1);
data.x = param.S;
data.y_prime = zeros(param.N,1);
data.x_prime = ones(param.N,1);

%Running forward system
fwd = @(uk) sysLeadingFast(uk, param, data);

[unknowns,fval,eflag] = fsolve(fwd, IC, options);

%
data.phi1_prime = ones(param.N,1);
data.phi2_prime = unknowns(1:param.N);
data.u2 = getEq2_13LeadingFast(param,data);



end