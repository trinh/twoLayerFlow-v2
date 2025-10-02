clear 
close all
%A script to bathc run leading orders test over diffrent parater ranges

% Mesh paramters
%N=[50,100,150,200,250,300,400,600,800,1000,1500]/2; %Number of points in top mesh
N = 800;


%Bottom mesh 
M_out = 200; %Numebr of points away from the orogin
M_in = [50]; %Number of points over region containeing topography

%Topo paramters
%top_H=[0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5]; 
top_H = [0.05,0.1,0.15];
top_w = [0.5];

L_left = [-40]; %point at which topo start

%Fluid speed
c2=1;

save1 = false;

%Code to set up file structor for saving
if save1 == true
    date = string(datetime("today"));
    
    typed = input('filename?');
    
    folder =  fullfile('../../NumericalExperiments/twoLayerFlow/leadingOrder/batch',date,typed);
    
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
                        for count7 = 1:length(c2)

                            param.N = N(count1);
                            param.M_out =M_out(count2);
                            param.M_in = M_in(count3);
                            param.M = 2*param.M_out+param.M_in;
                            param.top_H= top_H(count4); 
                            param.top_w = top_w(count5);
                            param.L_left = L_left(count6);
                            param.L_right = -param.L_left;
                            param.D = 0.7;
                            param.F = 0.2;
                            param.gamma = 1;
                            param.c2=c2(count7);

                            param.delttol = 1e-3;
                            param.inttol = 1e-8; 

                            param = setupGeometrySech(param);
                            param = callEq2_13SetUp(param);
                            [data,param] = singleRun_leading(param);
                            
                            if save1 == true
                                fileName = sprintf('N=_%d_M_out=_%d_M_in=_%d_top_H_%d_top_w=_%d_c2=_%d_L_right=%d.mat',param.N,param.M_out,param.M_in,param.top_H,param.top_w,param.c2,param.L_right);
    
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








