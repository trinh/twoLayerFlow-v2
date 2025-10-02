clear
close all
%A script to bathc run leading orders test over diffrent parater ranges

savefile = 1;
param.delttol = 1e-8;
param.inttol = 1e-8; 


% Mesh paramters
N = [500];
%N=3200;
%N = [100,200,400,800,1600,3200]; %Number of points in top mesh

%Bottom mesh
M_out = [100];
%M_out = [640];
%M_out = [5,10,20,40,80,160,320,640]; %Numebr of points away from the orogin
M_in = [100]; %Number of points over region containeing topography

%Topo paramters
top_H=[0.15,0.1,0.07];
%top_H = [0.05:0.05:0.3];
%top_w = 0.5;
top_w = [0.5];

L_left = -20; %point at which topo start

%Fluid speed
%D = [0.1,0.2,0.3,0.4,0.5,0.6,0.7];
%D = [0.1:0.2:0.5]
D =0.7;
gamma = 1;
%F = [0.05,0.075,0.1,0.125,0.15,0.175,0.2,0.225,0.25,0.275,0.3,0.325,0.35,0.375,0.4];
%F = [0.3:0.025:0.7];
F=[0.08:0.01:0.5];
    


%Code to set up file structor for saving
date = string(datetime("today"));

if savefile == 1
    typed = input('filename?');
    folder =  fullfile('../../../NumericalExperiments/twoLayerFlow/fullProblem/batch',date,typed);

    if ~exist(folder, 'dir')
        mkdir(folder)
    end
end





for count1 = 1:length(N)
    for count2 = 1:length(M_out)
        for count3 = 1:length(M_in)
            for count4 = 1:length(top_H)
                for count5 = 1:length(top_w)
                    for count6 = 1:length(L_left)
                        for count7 = 1:length(F)
                            for count8 = 1:length(D)

                                param.N = N(count1);
                                param.M_out =M_out(count2);
                                param.M_in = M_in(count3);
                                param.M = 2*param.M_out+param.M_in;
                                param.top_H= top_H(count4);
                                param.top_w = top_w(count5);
                                param.L_left = L_left(count6);
                                param.L_right = -param.L_left;
                                
                                param.D = D(count8);
                                param.F=F(count7);
                                param.gamma = gamma;
    
                                param = setupGeometrySech(param);
                                param = callEq2_13SetUp(param);


                                [data, eflag, fval] = singleRun_full(param);
                                data.eflag = eflag;
                                data.fval = fval;
                                if savefile == 1
                                    fileName = sprintf('N=%d_MOut=%d_MIn=%d_topH=%d_topW=%d_F=%d_D=%d.mat',param.N,param.M_out,param.M_in,param.top_H,param.top_w,param.F,param.D);
    
                                    fullFilePath = fullfile(folder, fileName);
                                    save(fullFilePath,'data','param');
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end