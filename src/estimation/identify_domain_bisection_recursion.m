function th = identify_domain_bisection_recursion(beta, epsilon, tl, tu, tol, mode, varargin)

switch mode
    case 'upper'
        threshold = 1 - epsilon;
    case 'lower'
        threshold =     epsilon;
end

% Compute midpoint
tm = 0.5*(tu + tl);

% Evaluate cumulative distribution function at the midpoint
betam = beta(tm);

% Check for convergence
Converged = abs(betam - threshold) < tol;

% Return if the algorithm has converged
if(Converged), th = tm; return; end

if(betam > threshold)
    % Repeat for the lower interval
    th = identify_domain_bisection_recursion(beta, epsilon, tl, tm, tol, mode, varargin{:});
else
    % Repeat for the upper interval
    th = identify_domain_bisection_recursion(beta, epsilon, tm, tu, tol, mode, varargin{:});
end
end