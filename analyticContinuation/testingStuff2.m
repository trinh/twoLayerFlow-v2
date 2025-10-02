close all
clear

[X,Y]=meshgrid(-4:0.005:4,-4:0.005:4);
sig = X +i*Y;


Z = (0:0.025:6)*i+1.5;
Xmax = [];
Ymax = [];
z1 = [];
for count =1:length(Z)
    z = Z(count);
    z1 = [z1 z];
    a = 1./((sig-z).^2+(B(sig)-1).^2);
    
%     [A,I1] = max(max(abs(a)),[],2);
%     [A,I2] = max(max(abs(a),[],2));

    LI = find(a>25);
    [I1, I2] = ind2sub(size(a), LI);
    

    Xmax = [Xmax; X(1,I2)'];
    Ymax = [Ymax; Y(I1,2)];
    
    figure(1)
    hold on
    contourf(X,Y,real(a),-10:0.5:10,EdgeColor="none")
    plot(Xmax, Ymax, '.',Color='red')
    plot(real(z1), imag(z1), 'o',Color='black')
    hold off
    drawnow


%     hold on
%     contourf(X,Y,imag(a),-10:0.5:10,EdgeColor="none")
%     plot(Xmax, Ymax,'o',Color='red')
%     hold off
%     drawnow


end

function out = B(x)
out = 0.5*sech(x).^2;
end