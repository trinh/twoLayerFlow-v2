function[data,param] = singleRun_leading(param)
%Give deafult values
if nargin == 0

    param = [];
    param.N =1000;
    param.M_out = 200;
    param.M_in = 200;
    param.M = 2*param.M_out+param.M_in;
    param.top_H = 0.2;
    param.top_w = 0.0005;
    param.L_left = -200;
    param.L_right = 200;
    param.D = 0.7;
    param.F = 0.2;
    param.gamma = 1;
    
    param.delttol = 1e-3;
    param.inttol = 1e-8; 
    
    param = setupGeometryStep(param);
    param = callEq2_13SetUp(param);
end

param.M = 2*param.M_out+param.M_in;
%param.mesh_rho = param.N/(param.L_right-param.L_left);





ic = ones(param.N,1); %vector of all unknowns we are solving for
                          
tic
[data] = forbesLeadingFast(param,ic);
data.time = toc;

%If no inputs plots calculated stuff
if nargin == 0
    hold on
    plot(param.S,data.phi1_prime)
    plot(param.S,data.phi2_prime,'-o')
    plot(param.X,data.u2,'-o')
    hold off
end


