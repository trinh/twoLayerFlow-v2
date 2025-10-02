
figure()
tiledlayout(2,2)
nexttile
surf(real(S),imag(S),real(data.chi_con))
nexttile
surf(real(S),imag(S),imag(data.chi_con))

nexttile
contourf(real(S),imag(S),real(data.chi_con))
nexttile
contourf(real(S),imag(S),imag(data.chi_con))