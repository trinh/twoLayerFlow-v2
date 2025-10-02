

clear
close all

testN = [1000];
testM = [400];
time1 = [];
time2 = [];


for count1 = [1:length(testN)]
    for count2 = [1:length(testM)]

    param = [];
    param.N = testN(count1);
    param.M_out = 100;
    param.M_in = testM(count2);
    param.M = 2*param.M_out+param.M_in;
    param.top_H = 0.2;
    param.top_w = 0.5;
    param.L_left = -80;
    param.L_right = 80;
    
    param.D = 0.3;
    param.gamma = 1;
    param.F = 0.25;
    
    param.delttol = 1e-3;
    param.inttol = 1e-8; 
    
    tic
    param = setupGeometrySech(param);
    param = callEq2_13SetUp(param);
    time1 = [time1,toc];
    
    tic
    [data,eflag,fval] = singleRun_full(param);
    time2 = [time2,toc];

    hold on
    plot(data.x,data.y,'o-')
    end
end


% Plot commands, etc. 

