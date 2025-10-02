function [out] = get_leading_phi2(points,param,data)

%Code for getting the phi2'/U_underbar at leading order in teh complex

%Input
%points     sacler/vector/matrix of points we wish to calculate the value of phi2'or U_underbar
%param      parameters from data
%data       data we need from earlier codes
%
%   pi*(x' phi2' - 1) = -Integral[G(x, s), {x, -infinity, infinity}

eps = 1e-10;
mytol = 1e-6;

%unpacking parmas
B_prime =param.B_prime;
B = param.B;
X = param.X;
sing_points = param.specialPoints;

% !!!!! Fix the sing_points
sing_points = [];

%Unpacking data
u2 = data.u2;
full_u2 = @(s) interp1(X, u2, s, 'linear');


out = zeros(size(points));

% For each s in points, compute the integral over the real line
for n=1:height(points)
    for m=1:width(points)

        s = points(n,m);
        G2 = @(x) ((B_prime(x)) .* (x-s) +(B(x)-1).*(full_u2(x).*(1+B_prime(x).^2)-1))...
            ./((x-s).^2+(B(x)-1).^2);

%         G2 = @(x) ((x-s).*(B_prime(x))  +(B(x)-1))...
%             ./((x-s).^2+(B(x)-1).^2);
        
        if isempty(sing_points) == 1
            out(n,m) = out(n,m) + integral(G2, -0.5, 0.5, ...
                                'AbsTol',mytol,'RelTol',mytol);
        else
            % Otherwise don't include special points
            disp('ahhh')
            for count=1:length(sing_points)
                disp('sing_points');
                keyboard
                out(n,m) = out(n,m) + integral(G2,sing_points(count-1)+eps,sing_points(count)-eps, ...
                                        'AbsTol',mytol,'RelTol',mytol);
            end
        end

        %out(n,m) = 0;
        
        
        % Check if we have exceeded the band
%         if abs(imag(points(n,m)))<abs(B(real(points(n,m)))-1)
%             out(n,m) =  1-(1/pi)*out(n,m);
%         else
%             adding in residue if we cross the into the outer region
%             disp('rethink the residue...coding needs to be completed');
%             keyboard
%             sr = real(points(n,m));
%             out(n,m) = 1-(1/pi)*out(n,m) + 1i*(-B_prime(sr)+full_u2(sr)*((1+B_prime(sr)^2)-1))/(-1+B_prime(sr));
%             out(n,m) = 1-(1/pi)*out(n,m); %+ 1i*(B_prime(sr))/(-1i+B_prime(sr).*(B(sr)-1));
% 
%         end
    out(n,m) =  1-(1/pi)*out(n,m);

    end
end


end


