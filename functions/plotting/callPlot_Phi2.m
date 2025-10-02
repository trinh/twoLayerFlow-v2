close all
clear


fileList = dir('*.mat');

figure
hold on
for k=1:length(fileList)
    fileName = fullfile(fileList(k).name);
    temp = load(fileName);

    plot(temp.param.S,temp.data.phi2_prime,'-o')
end



