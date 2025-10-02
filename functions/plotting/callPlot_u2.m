close all
clear


fileList = dir('*.mat');


figure
hold on
for k=1:length(fileList)
    fileName = fullfile(fileList(k).name);
    temp = load(fileName);

    plot(temp.param.X,temp.data.u2)
end