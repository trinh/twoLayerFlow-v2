clear

options = optimoptions(@fsolve,'Display','iter','MaxIterations',10,'FunctionTolerance',1e-12);

testN = [100,200,400,800,1600,3200];

t1 = [];
t2 = [];
errAvg = [];
errMax = [];

param = [];
param.M_out =50;
param.M_in = 50;
param.top_H = 0.2;
param.top_w = 0.5;
param.L_left = -5;
param.L_right = 5;
param.c2 = 1;
param.rho_1 = 0;
param.rho_2 = 2;


for count=1:length(testN)
    
    param.N = testN(count);
    param = setupGeometrySech(param);

    % Constructs mesh 
    data = [];
    data.x = param.S;
    data.x_prime = ones(param.N,1);
    data.y = ones(param.N,1);
    data.y_prime = zeros(param.N,1);
    
    
    data.phi2_prime = ones(param.N,1);
    
    
    % param.B_primex = 0*ones(param.M,1);
    % param.B_prime = @(x) 0;
    
    % param.Bx = zeros(param.M,1);
    % param.B = @(x) 0;
    
    data.x = 0.01*sin(param.S);
    data.x_prime = 0.01*cos(param.S);
    data.y = 1+0.01*cos(param.S);
    data.y_prime = -0.01*sin(param.S);

    tic
    phi1 = getEq2_11FullFast(param,data);
    
    t2 = [t2, toc];
    disp(t2(count))

    hold on
    plot(param.S,phi1,'o-')
  
end
