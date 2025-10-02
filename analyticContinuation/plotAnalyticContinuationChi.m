function fig = plotAnalyticContinuationChi(S, F)

fig = figure();
tiledlayout(2,2)
nexttile
surf(real(S),imag(S),real(F))
nexttile
surf(real(S),imag(S),imag(F))

nexttile
contourf(real(S),imag(S),real(F))
nexttile
contourf(real(S),imag(S),imag(F))