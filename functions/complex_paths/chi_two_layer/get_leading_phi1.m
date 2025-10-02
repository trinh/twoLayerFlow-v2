function [out] = get_leading_phi1(points,param,data)

%Code for getting the phi1'/U_bar at leading order in teh complex
%plain

%Input
%points      matrix of points we wish to calculate the value of phi2'/U_underbar
%param      parameters from data
%data       data we need from earlier codes

%Unpacking param
gamma = param.gamma;
lam = param.lam;
S = param.S;

%Unpacking data
phi1_prime = data.phi1_prime;



out = ones(size(points));

for n=1:height(points)
    for m=1:width(points)

        I2 = (phi1_prime-gamma)...
        ./((S-points(n,m)).^2+4*lam^2);

        out(n,m) = gamma+(2*lam/pi)*trapz(S,I2);
        

    end
end




end

