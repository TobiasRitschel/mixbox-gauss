function [L, dL, d2L] = evaluate_gaussian_cdf(x, theta)
% Compute derivatives?
ComputeFirstOrderDerivatives  = (nargout > 1);
ComputeSecondOrderDerivatives = (nargout > 2);

% Number of types of parameters
np = 2;

% Extract parameters
mu    = theta(         1:end/np);
sigma = theta(end/np + 1:end   );

% Number of points
K = numel(x);

% Number of basis functions
M = numel(mu);

% Auxiliary variable
aux = 1./(sqrt(2)*sigma);

% Standard variable
z = aux.*(x - mu);

% Evaluate basis function
L = 0.5*(1 + erf(z));

if(ComputeFirstOrderDerivatives)
    % Derivative of auxiliary variable
    daux_sigma = -1./(sqrt(2)*sigma.^2);

    % Derivatives of standard variable wrt. mean and standard deviation
    dz_mu    = -aux;
    dz_sigma = daux_sigma.*(x - mu);

    % Evaluate first-order derivatives
    dL_mu    = 1/sqrt(pi)*exp(-z.^2).*dz_mu;
    dL_sigma = 1/sqrt(pi)*exp(-z.^2).*dz_sigma;

    % Allocate memory
    dL = zeros(M, K, np);

    % Collect derivatives
    dL(:, :, 1) = dL_mu;
    dL(:, :, 2) = dL_sigma;

    if(ComputeSecondOrderDerivatives)
        % Derivative of auxiliary variable
        d2aux_sigma = 2./(sqrt(2)*sigma.^3);

        % Derivatives of standard variable wrt. mean and standard deviation
        d2z_mu       = 0;
        d2z_sigma    = d2aux_sigma.*(x - mu);
        d2z_mu_sigma = -daux_sigma;

        % Evaluate second-order derivatives
        d2L_mu       = 1/sqrt(pi)*(-2*exp(-z.^2).*z.*dz_mu   .^2     + exp(-z.^2).*d2z_mu);
        d2L_sigma    = 1/sqrt(pi)*(-2*exp(-z.^2).*z.*dz_sigma.^2     + exp(-z.^2).*d2z_sigma);
        d2L_mu_sigma = 1/sqrt(pi)*(-2*exp(-z.^2).*z.*dz_mu.*dz_sigma + exp(-z.^2).*d2z_mu_sigma);

        % Allocate memory
        d2L = zeros(M, K, np, np);

        % Collect derivatives
        d2L(:, :, 1, 1) = d2L_mu;
        d2L(:, :, 1, 2) = d2L_mu_sigma;
        d2L(:, :, 2, 1) = d2L_mu_sigma;
        d2L(:, :, 2, 2) = d2L_sigma;
    end
end