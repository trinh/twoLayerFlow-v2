function [x, nF, info] = broyden_good(F, x0, opts)
% BROYDEN_GOOD  Good Broyden method (Jacobian update) with Armijo backtracking.
%
%   [x, info] = broyden_good(F, x0, opts)
%
% Inputs
%   F      : function handle, F(x) returns residual vector (column)
%   x0     : initial guess (column vector)
%   opts   : (optional) struct with fields:
%       tolF        : residual norm tolerance (default 1e-8)
%       tolX        : step tolerance relative to 1+||x|| (default 1e-12)
%       maxit       : maximum nonlinear iterations (default 100)
%       gamma0      : initial B0 = gamma0 * I if no FD init (default 1.0)
%       init_fd     : true to initialise B0 by finite differences (default false)
%       fd_eps      : FD step for init (default sqrt(eps))
%       armijo_c1   : Armijo parameter in (0, 1e-1] (default 1e-4)
%       ls_max      : max backtracking steps (default 20)
%       restart_cond: restart if cond(B) > restart_cond (default 1e12)
%       verbose     : 0 silent, 1 per-iter (default 0)
%
% Outputs
%   x    : final iterate
%   info : struct with fields {ok,it,nF,nJv,res,alpha_hist,res_hist}

if nargin < 3, opts = struct(); end

% --- Defaults ---
tolF         = 1e-8;
tolX         = 1e-12;
maxit        = 100;
gamma0       = 1.0;
init_fd      = true;
fd_eps       = sqrt(eps);
armijo_c1    = 1e-4;
ls_max       = 10;
restart_cond = 1e10;
verbose      = 1;

% NEW: Jacobian refresh controls
refresh_every  = 0;      % 0 = disabled; else rebuild B every 'refresh_every' iters
refresh_tol    = 1e-2;   % adaptive trigger on secant violation (smaller = stricter)
refresh_mode   = 'fd';   % 'fd' = finite-diff rebuild; 'reset' = gamma0*I fallback
fd_central     = false;  % use central differences (2n evals) if true, else forward (n)

% --- Backtrack-triggered Jacobian refresh controls ---
ls_refresh_thresh = 5;    % 0 = off; e.g. 5 means: if backtracks >= 5, refresh
refresh_mode      = 'fd'; % 'fd' = finite-diff rebuild, 'reset' = gamma0*I
fd_central        = false;% central FD (2n evals) if true; forward (n) if false


% --- Override with opts if provided ---
if isfield(opts,'tolF'),         tolF = opts.tolF; end
if isfield(opts,'tolX'),         tolX = opts.tolX; end
if isfield(opts,'maxit'),        maxit = opts.maxit; end
if isfield(opts,'gamma0'),       gamma0 = opts.gamma0; end
if isfield(opts,'init_fd'),      init_fd = opts.init_fd; end
if isfield(opts,'fd_eps'),       fd_eps = opts.fd_eps; end
if isfield(opts,'armijo_c1'),    armijo_c1 = opts.armijo_c1; end
if isfield(opts,'ls_max'),       ls_max = opts.ls_max; end
if isfield(opts,'restart_cond'), restart_cond = opts.restart_cond; end
if isfield(opts,'verbose'),      verbose = opts.verbose; end
if isfield(opts,'refresh_every'),  refresh_every  = opts.refresh_every;  end
if isfield(opts,'refresh_tol'),    refresh_tol    = opts.refresh_tol;    end
if isfield(opts,'refresh_mode'),   refresh_mode   = opts.refresh_mode;   end
if isfield(opts,'fd_central'),     fd_central     = opts.fd_central;     end
if isfield(opts,'ls_refresh_thresh'), ls_refresh_thresh = opts.ls_refresh_thresh; end
if isfield(opts,'refresh_mode'),      refresh_mode      = opts.refresh_mode;      end
if isfield(opts,'fd_central'),        fd_central        = opts.fd_central;        end

%%
% --- Setup ---
x  = x0(:);
Fx = F(x); nF = 1;
phi = 0.5 * (Fx.'*Fx);
n   = numel(x);

alpha_hist = zeros(maxit,1);
res_hist   = zeros(maxit+1,1);
res_hist(1)= norm(Fx);
ok         = false;

%%
% --- Initialise B0 ---
if init_fd
    B = zeros(n,n);
    for j = 1:n
        ej = zeros(n,1); ej(j) = 1;
        B(:,j) = (F(x + fd_eps*ej) - Fx) / fd_eps;
    end
    nF = nF + n;
else
    B = gamma0 * eye(n);
end
%%
% --- Main loop ---
for k = 1:maxit
    % Residual-based termination
    if res_hist(k) <= tolF
        ok = true; break;
    end

    % Solve B s = -F
    s = -B \ Fx;

    % Step-size termination
    if norm(s) <= tolX * (1 + norm(x))
        ok = true; break;
    end

   % ---- Robust backtracking on phi(x)=0.5||F||^2 with one rebuild + safe exit ----
    tau       = 0.5;           % shrink factor
    min_alpha = 1e-12;         % lower bound for step
    phi_x     = phi;
    
    % Surrogate gradient for descent check: g ≈ B' * F
    g   = B.' * Fx;
    dg  = g.' * s;             % expected < 0
    
    tried_refresh = false;     % allow at most one rebuild per iteration
    
    while true
        % If s is not descent, switch to surrogate steepest descent
        did_sd = false;
        if ~(isfinite(dg) && dg < 0)
            s     = -g;
            dg    = - (g.' * g);
            did_sd = true;
        end
    
        alpha    = 1.0;
        ls_it    = 0;
        accept   = false;
        best_phi = inf; best_alpha = 0; best_Fx = [];  % track best finite trial
    
        % 1) Armijo sufficient decrease
        while ls_it < ls_max && alpha >= min_alpha
            x_trial   = x + alpha*s;
            Fx_trial  = F(x_trial); nF = nF + 1;
            phi_trial = 0.5 * (Fx_trial.' * Fx_trial);
    
            if isfinite(phi_trial)
                if phi_trial < best_phi
                    best_phi = phi_trial; best_alpha = alpha; best_Fx = Fx_trial;
                end
                if phi_trial <= phi_x + armijo_c1 * alpha * dg   % dg<0
                    accept = true; break;
                end
            end
    
            alpha = tau * alpha; ls_it = ls_it + 1;
        end
    
        % 2) If Armijo failed, insist on monotone decrease
        while ~accept && alpha >= min_alpha
            x_trial   = x + alpha*s;
            Fx_trial  = F(x_trial); nF = nF + 1;
            phi_trial = 0.5 * (Fx_trial.' * Fx_trial);
    
            if isfinite(phi_trial)
                if phi_trial < best_phi
                    best_phi = phi_trial; best_alpha = alpha; best_Fx = Fx_trial;
                end
                if phi_trial <= phi_x
                    accept = true; break;
                end
            end
    
            alpha = tau * alpha;
        end
    
        if accept
            % Accept the Armijo/monotone step
            x_new  = x + alpha*s;
            Fx_new = (exist('Fx_trial','var') && isequal(alpha,alpha)) * Fx_trial + ...
                     ~(exist('Fx_trial','var') && isequal(alpha,alpha)) * F(x_new); 
            phi    = 0.5 * (Fx_new.' * Fx_new);
            alpha_hist(k) = alpha;
            break;
        end
    
        % 3) No acceptable step found: try one rebuild/reset of B at current x
        if ~tried_refresh
            tried_refresh = true;
            if exist('refresh_mode','var') && strcmpi(refresh_mode,'fd')
                B = fd_jacobian(F, x, Fx, fd_eps, exist('fd_central','var') && fd_central);
                nF = nF + numel(x) * (1 + (exist('fd_central','var') && fd_central));
                if verbose, fprintf('  [iter %d] Rebuilt B by FD after LS failure\n', k); end
            else
                B = gamma0 * eye(numel(x));
                if verbose, fprintf('  [iter %d] Reset B = gamma0*I after LS failure\n', k); end
            end
            % Recompute search direction with refreshed B and try again
            s  = -B \ Fx;
            g  = B.' * Fx; dg = g.' * s;
            continue;
        end
    
        % 4) Still no acceptable step after rebuild: choose safe exit or tiny nonmonotone
        % Option A (default): stop cleanly
        if verbose
            fprintf('  [iter %d] Line search failed after rebuild (no decreasing step). Stopping.\n', k);
        end
        info.ok   = false;
        info.it   = k-1;
        info.nF   = nF;
        info.res  = norm(Fx);
        info.note = 'Line search failure: no decreasing step after rebuild';
        x = x;  % unchanged
        return;
    end
    
    % ---- After a successful accept, continue with (optional) Broyden update ----
    s_k = x_new - x;
    y_k = Fx_new - Fx;
    if ~did_sd
        denom = (s_k.'*s_k);
        if denom > 0
            B = B + ((y_k - B*s_k) * (s_k.')) / denom;   % good Broyden
        end
    end

%%
    % Optional restart if B becomes too ill-conditioned
    cB = cond(B);
    if isfinite(cB) && cB > restart_cond
        if verbose
            fprintf('  Restart B at iter %d (cond(B)=%.3e)\n', k, cB);
        end
            if init_fd
                B = zeros(n,n);
                for j = 1:n
                    ej = zeros(n,1); ej(j) = 1;
                    B(:,j) = (F(x + fd_eps*ej) - Fx) / fd_eps;
                end
                nF = nF + n;
            else
                B = gamma0 * eye(n);
            end
        end


         % --- Adaptive refresh trigger: secant violation ---
        % Measure how well B satisfies the latest secant: ||B*s_k - y_k|| / (||B||*||s_k|| + eps)
        Bs_minus_y = B*s_k - y_k;
        Bnorm = norm(B, 'fro');                % frob is cheap & stable here
        viol  = norm(Bs_minus_y) / (Bnorm*norm(s_k) + 1e-16);
        
        do_refresh = false;
        
        if viol > refresh_tol
            do_refresh = true;
        end
        
        % Also allow periodic refresh every 'refresh_every' iterations
        if refresh_every > 0 && mod(k, refresh_every) == 0
            do_refresh = true;
        end
        
        % If B is already terrible by conditioning, that restart ran above; we can still choose to rebuild.
        if do_refresh
            if strcmpi(refresh_mode, 'fd')
                % Rebuild at the **current accepted iterate** x_new using Fx_new we already have
                h = fd_eps;
                B = fd_jacobian(F, x_new, Fx_new, h, fd_central);
                % Count function calls: forward n, central 2n
                nF = nF + numel(x) * (1 + fd_central);
                if verbose
                    fprintf('  Rebuilt B by FD at iter %d (viol=%.2e)\n', k, viol);
                end
            else
                % Simple reset if requested
                B = gamma0 * eye(numel(x));
                if verbose
                    fprintf('  Reset B to gamma0*I at iter %d (viol=%.2e)\n', k, viol);
                end
            end
        end

    % Bookkeeping
    x   = x_new;
    Fx  = Fx_new;
    phi = phi_trial;

    alpha_hist(k) = alpha;
    res_hist(k+1) = norm(Fx);

    if verbose
        fprintf('it %3d: ||F||=%.3e, alpha=%.2f\n', k, res_hist(k+1), alpha);
    end
end

% --- Outputs ---
if ok
    last_res = res_hist(find(res_hist>0,1,'last'));
else
    last_res = norm(F(x)); % one last eval not counted in nF
end

info.ok         = ok;
info.it         = k - (~ok);
info.nF         = nF;
info.nJv        = 0;              % not used in Broyden
info.res        = last_res;
info.alpha_hist = alpha_hist(1:k);
info.res_hist   = res_hist(1:k+1);
end
%%
function J = fd_jacobian(F, x, Fx, h, central)
% FD_JACOBIAN  Finite-difference Jacobian at x using F(x) already known.
% central=false: forward  diff,  n extra F evals
% central=true : central  diff, 2n extra F evals (more accurate)
n = numel(x);
J = zeros(n,n);
if ~central
    for j = 1:n
        ej = zeros(n,1); ej(j) = 1;
        J(:,j) = (F(x + h*ej) - Fx) / h;
    end
else
    for j = 1:n
        ej = zeros(n,1); ej(j) = 1;
        J(:,j) = (F(x + h*ej) - F(x - h*ej)) / (2*h);
    end
end
end
