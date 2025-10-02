clear
close all

%script to genrate complex planes for the free surfaces x(s) y(s)

%load data we are taking the continuation of
% mydat = load('tests\sech.mat');
mydat = load('./tests/test2.mat');

%unpack data
S = mydat.param.S; 
x = mydat.data.x;
y = mydat.data.y;

param = mydat.param;
data = mydat.data;

%% Test plot our data
S = param.S;
ubar = data.phi2_prime;

figure(1)
plot(S, real(ubar))


%% %Set up the complex mesh points
num_real = 500;
num_imag = 400;
sx = linspace(-2, 2, num_real);

y0 = 1e-4;
sy = linspace(y0, 3, num_imag);
[SX, SY] = meshgrid(sx, sy);
S = SX + 1i*SY;

offeps = 1e-3;
%path = [-5 + 1i*offeps, -5 + 0.6i];

%%Test plot a square path in complex plain
path = [-5 + 1i*offeps, ...
        -5 + 0.6i, ...
        5 + 0.6i, ...
        5 + 1i*offeps, ...
        -5 + 1i*offeps];

myfunc = @(t, W) get_ode_chi(t, W, param, data);
[Svec, chi] = get_ode_line(path, 0, myfunc);    

plot3(real(Svec),imag(Svec),real(chi));
shg

% Re-construct the W vector
% Construct W vector
%W = zeros(6, length(Z));
% W(1,:) = Z;
% W(2,:) = 1;
% W(3,:) = param.gamma;
% W(4,:) = phi2_hat;

%%
p_0 = -2;
p_end = 2;
p_hight = 3; 

num_lines = 50; %nymber of bars
line_space = (p_end-p_0)/num_lines;

line_point_num = 50; %number of points on a line
line_point_dens = p_hight/line_point_num;

%start point of each bar
P = linspace(p_0,p_end,num_lines);

ZXr = []; 
ZXi = [];
%ZYr = [];
%ZYi = [];
SX = [];
SY = [];

% chi = @ode_chi;

%Calculate chi along the axis
[svec_left ic_left] = get_ode_line([0,p_0], 0, myfunc);
[svec_right ic_right] = get_ode_line([0,p_end], 0, myfunc);

%getting value of chi at the start of each bar
ic = [interp1(svec_left,ic_left,P(1:num_lines/2))...
    interp1(svec_right,ic_right,P(num_lines/2+1:end))];

%calculating surface
for count=1:length(P)
    [Svec, chi_mat] = get_ode_line([P(count) P(count)+p_hight*1i],ic(count),myfunc);
    
    tmp = interp1(imag(Svec), real(chi_mat(:,1)),linspace(0,p_hight,line_point_num));
    ZXr = [ZXr tmp(:)];
    tmp = interp1(imag(Svec), imag(chi_mat(:,1)),linspace(0,p_hight,line_point_num));
    ZXi = [ZXi tmp(:)];



    SX = [SX P(count)*ones(line_point_num,1)];
    tmp = linspace(0,p_hight,line_point_num);
    SY = [SY tmp(:)];
end

D = param.D; 


%%%ploting surafces 


figure('NumberTitle', 'off', 'Name', 'real chi(S) complex plot');

%title('x(S) complex plot')
tiledlayout(2,2)


nexttile
surface = surf(SX,SY,ZXr);set(surface, 'EdgeColor', 'none')



%figure('NumberTitle', 'off', 'Name', 'imag chi(S) complex plot');
%title('x(S) complex plot')


nexttile
surface = surf(SX,SY,ZXi);set(surface, 'EdgeColor', 'none')

nexttile
contourf(SX,SY,ZXr,20)

nexttile
contourf(SX,SY,ZXi,20)
set(gcf,'Color','white')

%figure('NumberTitle', 'off', 'Name', 'real chi(S) complex plot');
%title('x(S) complex plot')
figure()
tiledlayout(2,2)

nexttile
surface = surf(SX,SY,ZXr-((1-D)/(1+D))*(SY));set(surface, 'EdgeColor', 'none')

nexttile
surface = surf(SX,SY,ZXi+((1-D)/(1+D))*(SX));set(surface, 'EdgeColor', 'none')

%figure('NumberTitle', 'off', 'Name', 'imag chi(S) complex plot');
%title('x(S) complex plot')

nexttile
contourf(SX,SY,ZXr-((1-D)/(1+D))*(SY),20)

nexttile
contourf(SX,SY,ZXi+((1-D)/(1+D))*(SX),20)
set(gcf,'Color','white')




