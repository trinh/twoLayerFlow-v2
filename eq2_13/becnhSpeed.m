clear

options = optimoptions(@fsolve,'Display','iter','MaxIterations',10,'FunctionTolerance',1e-12);

testM = [2,2^2,2^3,2^4,2^5,2^6,2^7,2^8,2^9,2^10,2^11,2^12,2^13];

t1 = [];
t2 = [];
errAvg = [];
errMax = [];

param = [];
param.N = 100;
param.M_out =20;
param.top_H = 0.2;
param.top_w = 0.5;
param.L_left = -5;
param.L_right = 5;
param.c2 = 1;
param.rho_1 = 0;
param.rho_2 = 2;


for count=1:length(testM)
    
    param.M_in = testM(count);
    param.M = 2*param.M_out+param.M_in;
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
    
    data.x = sin(param.S);
    data.x_prime = cos(param.S);
    data.y = 2+cos(param.S);
    data.y_prime = -sin(param.S);

    tic
    u2 = getEq2_13FullFast(param,data);
    
    t2 = [t2, toc];
    disp(t2(count))

    hold on
    plot(param.X,u2,'o-')
  
end
