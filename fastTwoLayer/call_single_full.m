% This script runs a single instance

clear


param = [];
param.N =400;
param.M_out = 100;
param.M_in = 50;
param.M = 2*param.M_out+param.M_in;
param.top_H = 0.1;
param.top_w = 0.5;
param.L_left = -50;
param.L_right = 50;
param.D = 0.7;
param.F = 0.3;
param.gamma = 1;

param.delttol = 1e-3;
param.inttol = 1e-8; 

param = setupGeometrySech(param);
param = callEq2_13SetUp(param);

[data,eflag,fval] = singleRun_full(param);

% Plot commands, etc. 

