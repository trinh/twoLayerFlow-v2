function [data,eflag,fval] = Forbes_93(param,IC)
%Function that solves the Forbes 93 system


options = optimoptions(@fsolve,'Display','iter','MaxIterations',10,'UseParallel',false);

%Unpaking paramters

N = param.N;
S = param.S;
D = param.D;
gamma = param.gamma;
F = param.F;

if D~=0
    fwd = @(uk) full_two_layer_sys(uk, param);
else
    %Special case for if the densoty is zero in the top layer
    %DOES not work need to rewrite the code
    print('we should not be here')
    fwd = @(uk) Sys_D_0(uk, param);
   
end
[unknowns,fval,eflag] = fsolve(fwd, IC, options);
%[unknowns,fval, eflag] = broyden_good(fwd, IC);

%Extracting the solved system
if D~=0

    data.y_prime = unknowns(1:N);
    data.x_prime = (1-data.y_prime.^2).^(1/2);

    data.y = 1 + cumtrapz(S, data.y_prime);
    data.x = S(1) + cumtrapz(S, data.x_prime);
    data.phi1_prime = getEq2_11FullFast(param,data);
    data.phi2_prime = ((1-D*gamma^2) + 2/(F^2)*(1-D)*(1-data.y) + D*(data.phi1_prime).^2).^(1/2);

    data.u2 = getEq2_13FullFast(param,data);
else
    data.y_prime = unknowns(1:N);
    data.phi2_prime =unknowns(1+N: 2*N);
    data.u2 = unknowns(1+2*N:end);
    data.x_prime = (1-data.y_prime.^2).^(1/2);
    
    data.y = 1 + cumtrapz(S, data.y_prime);
    data.x = S(1) + cumtrapz(S, data.x_prime);
    
    %data.phi2_prime = ((1-D*gamma^2) + 2/(F^2)*(1-D)*(1-data.y) + D*(data.phi1_prime).^2).^(1/2);
end



end