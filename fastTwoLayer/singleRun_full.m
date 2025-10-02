function [data1, eflag, fval] = singleRun_full(param)
% SINGERUN runs a single instance of the Forbes solver

if nargin == 0
    clear
    param = [];
    param.N = 800;
    param.M_out =100;
    param.M_in = 30;
    param.M = 2*param.M_out+param.M_in;
    param.top_H = 0.1;
    param.top_w = 0.5;
    param.L_left = -10;
    param.L_right = 10;
    param.c2 = 1;
    param.rho_1 = 3;
    param.rho_2 = 10;
    param.D = param.rho_1/param.rho_2;
    param = setupGeometryTanh(param);    
end

%Script that solves the full flow problem

ic = zeros(param.N,1);
tic
[data1,eflag,fval] = Forbes_93(param,ic); %Running the solver
data1.time = toc;

% ic = zeros(param.N,1);
% tic
% [data2,eflag,fval] = Forbes_93_New(param,ic); %Running the solver
% data2.time = toc;

if nargin == 0
    hold on
    plot(data1.x,data1.y,'k  -.')
    %plot(param.X,param.Bx)
    hold off
end


end


