function [t0, tf] = identify_domain(beta, epsilon, varargin)

% Options
opts = [];
if(nargin > 2), opts = varargin{1}; end

% Function tolerance
tol = 1e-15;
if(~isempty(opts) && isfield(opts, 'bisection_tol')), tol = opts.bisection_tol; end

%% Lower point of dominant domain
% Initial guesses of endpoints
tl = 0;
tu = 1;

% Determine feasible initial domain (lower)
[tl, tu] = determine_feasible_interval(tl, tu, beta, epsilon, 'lower', varargin{2:end});

% Solve for the lower bound of the dominant domain
t0 = identify_domain_bisection_recursion(beta, epsilon, tl, tu, tol, 'lower', varargin{2:end});

%% Upper point of dominant domain
% Initial guesses of endpoints
tl = 0;
tu = 1;

% Determine feasible initial domain (upper)
[tl, tu] = determine_feasible_interval(tl, tu, beta, epsilon, 'upper', varargin{2:end});

% Solve for the upper bound of the dominant domain
tf = identify_domain_bisection_recursion(beta, epsilon, tl, tu, tol, 'upper', varargin{2:end});
end

function [tl, tu] = determine_feasible_interval(tl, tu, beta, epsilon, mode, varargin)
% This function presumes that tl <= tu

% Interval length
dt = tu - tl;

switch mode
    case 'upper'
        threshold = 1 - epsilon;
    case 'lower'
        threshold =     epsilon;
end

while(true)
    % Evaluate cumulative distribution function
    betal = beta(tl, varargin{:});
    betau = beta(tu, varargin{:});
    
    % Check for convergence
    Converged = (betal < threshold) && (threshold < betau);

    % Update domain
    if(Converged)
        break;
    elseif(betal > threshold)
        tl = tl - dt;
    elseif(betau < threshold)
        tu = tu + dt;
    end
end
end