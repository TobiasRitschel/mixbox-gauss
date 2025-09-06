function [c, mu, sigma, obj, exitflag, output] = identify_kernel(t, M, alpha, varargin)

% Options
opts = [];
if(nargin > 3), opts = varargin{1}; end

% fmincon options
fmincon_opts = optimoptions('fmincon');
if(~isempty(opts) && isfield(opts, 'fmincon_opts') && ~isempty(opts.fmincon_opts))
    fmincon_opts = opts.fmincon_opts;
end

% Matlab routines with double kernel computations
objective_gradient_routine = @least_squares_kernel_objective;
hessian_routine            = @least_squares_kernel_objective_hessian;

% Evaluate true kernel
alphameas = alpha(t, varargin{2:end});

% Overwrite specific fmincon settings
fmincon_opts = optimoptions(fmincon_opts, ...
    'SpecifyObjectiveGradient', true,          ...
    'HessianFcn',               hessian_routine);

%% Estimate kernel parameters
% Number of basis functions
n = 2*M+1;

% Initial guess of interpolation coefficients and forgetting rate
c0     = ones(n, 1)/n;
mu0    = linspace(min(t), max(t), n)';
sigma0 = 0.5*(max(t) - min(t))/n*ones(n, 1);

% Collect initial guesses
inp0 = [c0; mu0; sigma0];

% Inequality constraint system matrix and right-hand side
A = [];
B = [];

% Equality constraint system matrix and right-hand side
Aeq = [ones(1, n), zeros(1, 2*n)];
Beq = 1;

% Bounds
ub = [ ones(  n, 1);  inf(n, 1);   inf(n, 1)];
lb = [zeros(  n, 1); -inf(n, 1); zeros(n, 1)];

% Nonlinear constraint function
nonlcon = [];

% Estimate the interpolation coefficients
[sol, obj, exitflag, output, lambda, grad, hessian] = ...
    fmincon(objective_gradient_routine, ...
    inp0, A, B, Aeq, Beq, lb, ub, nonlcon, fmincon_opts, ...
    t, alphameas, n); %#ok

% Parameters in approximate (mixed Erlang) kernel
c     = sol(       1:n );
mu    = sol(  n + (1:n));
sigma = sol(2*n + (1:n));