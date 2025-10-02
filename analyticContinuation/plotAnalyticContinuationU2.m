
figure()
tiledlayout(2,2)
nexttile
surf(real(S),imag(S),real(data.u2_con))
nexttile
surf(real(S),imag(S),imag(data.u2_con))

nexttile
contourf(real(S),imag(S),real(data.u2_con))
nexttile
contourf(real(S),imag(S),imag(data.u2_con))