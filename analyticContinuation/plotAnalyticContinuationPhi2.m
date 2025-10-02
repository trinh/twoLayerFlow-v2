function fig = plotAnalyticContinuationPhi2(S, F, param)

fig = figure();
tiledlayout(2,2)
nexttile
surface = surf(real(S),imag(S),real(F));set(surface, 'EdgeColor', 'none')
xlabel('Re(z)')
ylabel('Im(z)')
zlabel('Re(U(z))')
box on
grid on
nexttile
surface = surf(real(S),imag(S),imag(F));set(surface, 'EdgeColor', 'none')
xlabel('Re(z)')
ylabel('Im(z)')
zlabel('Im(U(z))')
box on
grid on

nexttile
hold on
contourf(real(S),imag(S),real(F),100)
plot(param.X,1-param.Bx,'r','LineWidth',1.5)
plot(0,1-param.B(0),'* r','LineWidth',1.5)
xlim([-1,1])
xlabel('Re(z)')
ylabel('Im(z)')
hold off
box on
nexttile
hold on
contourf(real(S),imag(S),imag(F),100)
plot(param.X,1-param.Bx,'r','LineWidth',1.5)
plot(0,1-param.B(0),'* r','LineWidth',1.5)
xlim([-1,1])
xlabel('Re(z)')
ylabel('Im(z)')
hold off
grid on
