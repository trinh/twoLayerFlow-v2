close all 
clear

input = load('N=_500_M_out=_100_M_in=_200_top_H_1.000000e-02_c1=_1_c2=_1_top_w=_5.000000e-01_step.mat');

param = input.param;
data = input.data;

B = @(x) getTop_step(x,param.top_H,param.top_w);

param.B = B;

new_u2 = (1/pi)*get_I3_leading_removal(param,data)+1;

X = param.X;
cor_u2 = data.cor_u2;

figure()
plot(X,new_u2)
hold on
plot(X,cor_u2)

figure()
plot(X,cor_u2-new_u2)