function [param,data] = get_continuation(S,param,data)
    %Fucntion to get the analytic contimuation for unknowns
    %x,y,phi1',phi2',u2
    
    if nargin == 0
        mydat = load('./tests/test2.mat');


    param = mydat.param;
    data = mydat.data;

    num_real = 200;
    num_imag = 100;
    sx = linspace(-1, 1, num_real);

    y0 = 1e-4;
    sy = linspace(y0, 1.5, num_imag);
    [SX, SY] = meshgrid(sx, sy);
    S = SX + 1i*SY;
    end




    data.x_con = S; 
    data.y_con = 1;
    data.phi1_prime_con = 1;

    data.phi2_prime_con = get_leading_phi2(S,param,data);
    data.u2_con = get_leading_u2(S,param,data);

    if  nargin == 0
        plotAnalyticContinuationPhi2
        %plotAnalyticContinuationU2
    end

end


