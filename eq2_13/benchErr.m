clear

options = optimoptions(@fsolve,'Display','iter','MaxIterations',10,'FunctionTolerance',1e-12);

testM = [10,15,20,40,50,100,200,400,1000];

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
    
    
    ic = ones(param.M,1);
    fwd = @(uk) getEq2_13fullNew(param,data,uk);
    
    tic
    u1 = fsolve(fwd,ic,options);
    tmp = toc;
    t1 = [t1,tmp];
    disp(['fsolve took = ', num2str(tmp)]);
     
    tic
    u2 = getEq2_13FullFast(param,data);
    t2 = [t2, toc];
    
    hold on
    plot(param.X,u1,'o-')
    plot(param.X,u2,'o-')

    errMax = [errMax, max(abs(u1-u2))];
    errAvg = [errAvg, sum(abs(u1-u2))/param.M];
end
