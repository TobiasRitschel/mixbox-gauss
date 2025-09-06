function [alpha, l] = evaluate_kernel(t, c, theta)

% Evaluate basis functions
l = evaluate_basis_functions(t, theta);

% Evaluate approximate cdf
alpha = l'*c;