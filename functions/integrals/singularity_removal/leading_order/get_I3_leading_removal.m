function [out] = get_I3_leading_removal(param,data)
%---------------------------------------------------------------------------
%Function to compute u2 bottom velocity at leading order with the
%singualrites subtracted
%--------------------------------------------------------------------------


%Unpack param and data
X = param.X;
S = param.S;
Bx = param.Bx;
Bprimex = param.B_primex;
B = param.B;
sing_points = param.specialPoints;

phi2_prime = data.phi2_prime;
u2 = data.u2;
x = data.x;





out = zeros(length(u2),1);



for count=1:length(u2)
    H1 = ((phi2_prime-1).*(1-Bx(count)) )...
        ./((x-X(count)).^2+(1-Bx(count)).^2);


    H2_1 = ((Bprimex-Bprimex(count)) .* (X-X(count)) +(Bx-Bx(count)).*(u2.*(1+Bprimex.^2)-u2(count)*(1+Bprimex(count).^2)))...
        ./((X-X(count)).^2+(Bx-Bx(count)).^2);

    for k = 1:length(H2_1)
        if isnan(H2_1(k))
            H2_1(k)=0;
        end
    end

%    int = @(sig) (Bprimex(count).*(sig - X(count)) + (u2(count).*(1+Bprimex(count).^2)-1).*(B(sig)-Bx(count)))./...
%         ((sig-X(count)).^2+(B(sig)-Bx(count)).^2);

   F = @(count,sig) Bprimex(count) + (u2(count).*(1+Bprimex(count).^2)-1).*(B(sig)-Bx(count))./(sig - X(count));

   G = @(count,sig) (1 + ((B(sig) - Bx(count)) ./ (sig -X(count))).^2);

   X_est = @(sig) X_est1(X,sig);
% 
   H2_2 = getIntCp(F,G,X_est,X(count),X,count,sing_points);

    out(count) =  trapz(S,H1) - trapz(X,H2_1)+ H2_2;
        %+integral(H2_2,2*X(1),X(count)-eps) + integral(H2_2,X(count)+eps,2*X(end));
        
end
    %keyboard
end

function[out] = X_est1(X,point)
    out = interp1(X,X,point,'pchip');
end


