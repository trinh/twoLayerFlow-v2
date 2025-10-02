close all
clear

%folderPath  = fullfile('Outputs\batch\10-Feb-2025\sech_density\');
folderPath  = fullfile('../../../NumericalExperiments/twoLayerFlow/fullProblem/batch/18-Jun-2025/bigTopoSweep/');

fileList = dir(fullfile(folderPath,'*.mat'));

A1 = [];
F1 = [];
H1 = [];
W1 = [];

A2 = [];
F2 = [];
H2 = [];
W2 = [];

for count=1:length(fileList)
    fileName = fullfile(folderPath, fileList(count).name);
    input = load(fileName);
    
    if input.param.F ~= 0.6
        y = input.data.y;
        
        start = 3*floor(length(y)/5);
        endpoint = 5*floor(length(y)/5);
        
        peak1 = y(start-1);
        done = 0;
        for count2=start:endpoint-1
            if y(count2)>peak1 && y(count2+1)<y(count2)
                peak1 = y(count2);
                break
            end
        end
        
        done = 0;
        trough1 = y(start-1);
        for count2=start:endpoint-1
            if y(count2)<trough1 && y(count2+1)>y(count2)
                trough1 = y(count2);
                break
            end
        end
    
    
    
    %     peak1 = max(y(3*floor(length(y)/5):4*floor(length(y)/5)));
    %     trough1 = min(y(3*floor(length(y)/5):4*floor(length(y)/5)));
        amp = peak1-trough1;
        if input.data.eflag > 0
            A1 = [A1,amp];
            F1 = [F1,input.param.F];
            
            %C1 = [C1,input.param.D];
            H1 = [H1,(input.param.top_H)];
            W1 = [W1,(input.param.top_w)];
        else
            A2 = [A2,amp];
            F2 = [F2,input.param.F];
            %C2 = [C2,input.param.D];
            H2 = [H2,(input.param.top_H)];
            W2 = [W2,(input.param.top_w)];
        end
    end
end


figure()
hold on
scatter(H1,log(A1),50,W1,'filled','o')
scatter(H2,log(A2),50,W2,'filled','d')
hold off
colormap("turbo")
ylabel('log(A)')
xlabel('hight')
%xlim([0,0.5])
%clim([0.1,0.6])
grid on

figure()
hold on
scatter(W1,log(A1),50,H1,'filled','o')
scatter(W2,log(A2),50,H2,'filled','d')
hold off
colormap("turbo")
ylabel('log(A)')
xlabel('width')
%clim([0.1,0.6])
grid on

figure()
hold on
scatter(H1./W1,log(A1),50,W1,'filled','o')
scatter(H2./W2,log(A2),50,W2,'filled','d')
hold off
colormap("turbo")
ylabel('log(A)')
xlabel('height/width')
%clim([0.1,0.6])
grid on

