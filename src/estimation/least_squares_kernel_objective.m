function [phi, dphi] = least_squares_kernel_objective(inp, t, alpha, n)
% Compute derivatives?
ComputeFirstOrderDerivatives  = (nargout > 1);

% Number of basis functions
n = numel(inp)/3;

% Number of types of basis function parameters
np = numel(inp)/n - 1;

% Indices
idxc     =      1:   n ;
idxtheta = n + (1:np*n);

% Extract inputs
c     = inp(idxc);
theta = inp(idxtheta);

% Points in left rectangle rule
idx = 1:numel(t)-1;

% Choose the left points in the integral discretization
tl = t(idx);

% Compute the time intervals
dt = diff(t);

if(ComputeFirstOrderDerivatives)
    % Evaluate basis functions
    [l, dl] = evaluate_basis_functions(tl, theta);
else
    % Evaluate basis functions
    l = evaluate_basis_functions(tl, theta);
end

% Evaluate approximations
alphahat = l'*c;

% Error
e = alpha(idx) - alphahat';

% Precomputation
edt = e.*dt;

% Objective function
phi = 0.5*(edt*e');

if(ComputeFirstOrderDerivatives)
    % Derivatives of basis functions
    dalphahat_c     = l';
    dalphahat_theta = dl.*c;

    % Derivatives of error
    de_c     = -dalphahat_c;
    de_theta = -dalphahat_theta;

    % Derivatives of objective function wrt. basis function parameters
    dphi_c     = pagemtimes(edt, 'None', de_c,     'None'     );
    dphi_theta = pagemtimes(edt, 'None', de_theta, 'Transpose');

    % Collect derivatives
    dphi(idxc    ) = dphi_c;
    dphi(idxtheta) = dphi_theta(:);
end
end