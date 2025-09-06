function [l, dl, d2l] = evaluate_basis_functions(x, theta)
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
l = aux/sqrt(pi).*exp(-z.^2);

if(ComputeFirstOrderDerivatives)
    % Derivative of auxiliary variable
    daux_sigma = -1./(sqrt(2)*sigma.^2);

    % Derivatives of standard variable wrt. mean and standard deviation
    dz_mu    = -aux;
    dz_sigma = daux_sigma.*(x - mu);

    % Evaluate first-order derivatives
    dl_mu    = -aux/sqrt(pi).*exp(-z.^2).*(2*z.*dz_mu);
    dl_sigma = -aux/sqrt(pi).*exp(-z.^2).*(2*z.*dz_sigma) + daux_sigma/sqrt(pi).*exp(-z.^2);

    % Allocate memory
    dl = zeros(M, K, np);

    % Collect derivatives
    dl(:, :, 1) = dl_mu;
    dl(:, :, 2) = dl_sigma;

    if(ComputeSecondOrderDerivatives)
        % Derivative of auxiliary variable
        d2aux_sigma = 2./(sqrt(2)*sigma.^3);

        % Derivatives of standard variable wrt. mean and standard deviation
        d2z_mu       = 0;
        d2z_sigma    = d2aux_sigma.*(x - mu);
        d2z_mu_sigma = -daux_sigma;

        % Evaluate second-order derivatives
        d2l_mu       = -aux/sqrt(pi).*exp(-z.^2).*2.*(dz_mu.^2 + z.*d2z_mu) ...
            + aux/sqrt(pi).*exp(-z.^2).*(2*z.*dz_mu).^2;
        d2l_sigma    = -daux_sigma/sqrt(pi).*exp(-z.^2).*(2*z.*dz_sigma) ...
            + aux/sqrt(pi).*exp(-z.^2).*(2*z.*dz_sigma).^2 ...
            - aux/sqrt(pi).*exp(-z.^2).*2.*(dz_sigma.^2 + z.*d2z_sigma) ...
            + d2aux_sigma/sqrt(pi).*exp(-z.^2) ...
            - daux_sigma/sqrt(pi).*exp(-z.^2).*(2*z.*dz_sigma);
        d2l_mu_sigma = aux/sqrt(pi).*exp(-z.^2).*(2*z.*dz_sigma).*(2*z.*dz_mu) ...
            - aux/sqrt(pi).*exp(-z.^2).*2.*(dz_mu.*dz_sigma + z.*d2z_mu_sigma) ...
            - daux_sigma/sqrt(pi).*exp(-z.^2).*(2*z.*dz_mu);

        % Allocate memory
        d2l = zeros(M, K, np, np);

        % Collect derivatives
        d2l(:, :, 1, 1) = d2l_mu;
        d2l(:, :, 1, 2) = d2l_mu_sigma;
        d2l(:, :, 2, 1) = d2l_mu_sigma;
        d2l(:, :, 2, 2) = d2l_sigma;
    end
end