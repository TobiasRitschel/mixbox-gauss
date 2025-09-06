function d2phi = least_squares_kernel_objective_hessian(inp, ~, t, alpha, n)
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

% Evaluate basis functions
[l, dl, d2l] = evaluate_basis_functions(tl, theta);

% Number of types of parameters
np = size(dl, 3);

% Evaluate approximations
alphahat = l'*c;

% Error
e = alpha(idx)' - alphahat;

% Precomputation
edt = e.*dt;

% Derivatives of basis functions
dalphahat_c     =  l';
dalphahat_theta = dl.*c;

% Derivatives of error
de_c     = -dalphahat_c;
de_theta = -dalphahat_theta;

% Derivatives of basis functions
d2alphahat_c_theta = pagetranspose(dl);
d2alphahat_theta   = d2l.*c;

% Derivatives of error
d2e_c_theta = d2alphahat_c_theta;
d2e_theta   = d2alphahat_theta;

% Allocate memory
d2phi = zeros((np+1)*n, (np+1)*n);

% Derivatives of objective function wrt. basis function parameters (without
% cross terms)
d2phi_c       = de_c'*de_c;
d2phi_c_theta = pagemtimes(edt, 'Transpose', d2e_c_theta, 'None'     );
d2phi_theta   = pagemtimes(edt, 'Transpose', d2e_theta,   'Transpose');

% Insert derivatives
d2phi(idxc, idxc) = d2phi_c;

% Collect derivatives
for i = 1:np
    % Indices
    idxthetai = idxtheta((i-1)*n + (1:n));

    % Insert derivatives
    d2phi(idxc,      idxthetai) = diag(d2phi_c_theta(1, :, i   ));
    d2phi(idxthetai, idxc     ) = diag(d2phi_c_theta(1, :, i   ));
    d2phi(idxthetai, idxthetai) = diag(d2phi_theta  (1, :, i, i));

    % Add cross-terms
    d2phi(idxthetai, idxthetai) = d2phi(idxthetai, idxthetai) ...
        + de_theta(:, :, i)*de_theta(:, :, i)';

    d2phi(idxc,      idxthetai) = d2phi(idxc,      idxthetai) ...
        + de_c'*de_theta(:, :, i)';

    d2phi(idxthetai, idxc     ) = d2phi(idxthetai, idxc     ) ...
        + de_theta(:, :, i)*de_c;

    for j = 1:i-1
        % Indices
        idxthetaj = idxtheta((j-1)*n + (1:n));

        % Insert derivatives
        d2phi(idxthetai, idxthetaj) = diag(d2phi_theta(1, :, i, j));
        d2phi(idxthetaj, idxthetai) = diag(d2phi_theta(1, :, j, i));

        % Add cross-terms
        d2phi(idxthetai, idxthetaj) = d2phi(idxthetai, idxthetaj) ...
            + de_theta(:, :, i)*de_theta(:, :, j)';

        d2phi(idxthetaj, idxthetai) = d2phi(idxthetaj, idxthetai) ...
            + de_theta(:, :, j)*de_theta(:, :, i)';
    end
end
end