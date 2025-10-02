% Example: solve F(x) = 0 for Rosenbrock-like system
F = @(x) [10*(x(2)-x(1)^2);
          1 - x(1)];
x0 = [-1.2; 1.0];

opts = struct('tolF',1e-10,'verbose',1,'init_fd',true);
[x, info] = broyden_good(F, x0, opts);

disp(x), disp(info)
