clear

options = optimoptions(@fsolve,'Display','iter','FunctionTolerance',1e-12);

testN = [100,200,400,800];

t1 = [];
t2 = [];
errAvg = [];
errMax = [];


benchDat = load('N=_3200_M_out=_50_M_in=_50_top_H_2.000000e-01_top_w=_5.000000e-01_c2=_1_D=_7.000000e-01.mat');

param = benchDat.param;

for count=1:length(testN)
    %Need to interp on to new top mesh
    
    param.N = testN(count);
    param.S = linspace(param.L_left,param.L_right,param.N)';
    param.n_l = param.S(2) - param.S(1);

    data.x = interp1(benchDat.param.S,benchDat.data.x,param.S);
    data.x_prime = interp1(benchDat.param.S,benchDat.data.x_prime,param.S);
    data.y = interp1(benchDat.param.S,benchDat.data.y,param.S);
    data.y_prime = interp1(benchDat.param.S,benchDat.data.y_prime,param.S);
   
    
    ic = ones(param.N,1);
    fwd = @(uk) getEq2_11(param,data,uk);
    
    tic
    phi1 = fsolve(fwd,ic,options);
    tmp = toc;
    t1 = [t1,tmp];
    disp(['fsolve took = ', num2str(tmp)]);
     
    tic
    phi2 = getEq2_11FullFast(param,data);
    t2 = [t2, toc];
    
%     hold on
%     plot(param.S,phi1,'o-')
%     plot(param.S,phi2,'o-')

    errMax = [errMax, max(abs(phi1-phi2))];
    errAvg = [errAvg, sum(abs(phi1-phi2))/param.N];
end

hold on
plot(log(testN),log(errMax),'o')
plot(log(testN),log(errAvg),'o')



