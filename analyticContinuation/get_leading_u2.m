function [out] = get_leading_u2(points,param,data)

%Code for getting the u at leading order in the complex

%Input
%points     scaler/vector/matrix of points we wish to calculate the value of phi2'or U_underbar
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
S = param.S;
sing_points = param.specialPoints;

% !!!!! Fix the sing_points
sing_points = [];

%Unpacking data
u2 = data.u2;

full_u2 = @(s) interp1(X, u2, s, 'linear');
full_phi2 =  @(s) interp1(S, data.phi2_prime, s, 'linear');


out = zeros(size(points));

% For each s in points, compute the integral over the real line
for n=1:height(points)
    for m=1:width(points)

        s = points(n,m);

        G1 = @(x) ((full_phi2(x)-1).*(1-B(s)))...
        ./((x-s).^2+(1-B(s))^2);

        G2 = @(x) ((B_prime(x)) .* (x-s) +(B(x)-B(s)).*(full_u2(x).*(1+B_prime(x).^2)-1))...
            ./((x-s).^2+(B(x)-B(s)).^2);
        
        if isempty(sing_points) == 1
            out(n,m) = out(n,m) + integral(G1, param.L_left, param.L_right, ...
                                'AbsTol',mytol,'RelTol',mytol);
            out(n,m) = out(n,m) - integral(G2,param.L_left,real(s)-eps,...
                                "AbsTol",mytol,"RelTol",mytol)...
                -integral(G2,real(s)+eps,param.L_right,...
                            "AbsTol",mytol,"RelTol",mytol);

        else
            % Otherwise don't include special points
            for count=1:length(sing_points)
                disp('sing_points');
                keyboard
                out(n,m) = out(n,m) + integral(G2,sing_points(count-1)+eps,sing_points(count)-eps, ...
                                        'AbsTol',mytol,'RelTol',mytol);
            end
        end

        %out(n,m) = 0;
        
        
        % Check if we have exceeded the band
        if imag(s) == 0
            out(n,m) =  1+(1/pi)*out(n,m);
        elseif abs(imag(points(n,m)))<abs(B(real(points(n,m)))-1)
            out(n,m) = (1+(1/pi)*out(n,m))/(1-1i*B_prime(real(s)));

        else
            %adding in residue if we cross the into the outer region
            %disp('rethink the residue...coding needs to be completed');
            %keyboard
            %sr = real(points(n,m));
            out(n,m) = (full_phi2(real(s))+(1/pi)*out(n,m))/(1-1i*B_prime(real(s)));
        end


    end
end


end


