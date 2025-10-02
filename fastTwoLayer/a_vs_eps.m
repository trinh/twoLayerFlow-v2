% close all
% clear

%folderPath  = fullfile('Outputs\batch\10-Feb-2025\sech_density\');
folderPath  = fullfile('../../../NumericalExperiments/twoLayerFlow/fullProblem/batch/22-Jul-2025/testChi2/');

fileList = dir(fullfile(folderPath,'*.mat'));

A1 = [];
F1 = [];
C1 = [];

A2 = [];
F2 = [];
C2 = [];

for count=1:length(fileList)
    fileName = fullfile(folderPath, fileList(count).name);
    input = load(fileName);
    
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
        
        C1 = [C1,input.param.D];
        %C1 = [C1,(input.param.top_w/input.param.top_H)];
    else
        A2 = [A2,amp];
        F2 = [F2,input.param.F];
        C2 = [C2,input.param.D];
        %C2 = [C2,(input.param.top_w/input.param.top_H)];
    end

end


%figure()
hold on
scatter(1./F1.^2,log(A1),50,C1,'o')
scatter(1./F2.^2,log(A2),50,C2,'d')
hold off
colormap("turbo")
xlabel('1/F^2')
ylabel('log(A)')
set(gcf,'Color','white')
grid on
box on
%xlim([5,100])
clim([0,0.8])



