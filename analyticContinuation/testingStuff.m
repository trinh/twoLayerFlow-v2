clear
close all

mydat = load('./tests/test2.mat');

B = mydat.param.B;
Bprime = mydat.param.B_prime;

u2 = mydat.data.u2;
X1 = mydat.param.X;



[X,Y]=meshgrid(-0.1:0.005:0.1,0:0.02:2);
Z = X +i*Y;

full_u2 = @(x) interp1(X1, u2, x, 'linear');
myInt = @(sig,z) (Bprime(sig).*(sig-z)+(B(sig)-1).*(full_u2(sig).*(1-Bprime(sig).^2))-1)...
./((sig-z).^2+(B(sig)-1).^2);

surf(X,Y,real(-1/pi*myInt(X,i*Y))+1)

