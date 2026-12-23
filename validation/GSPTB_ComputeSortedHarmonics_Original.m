function [U_out,Lambda_out] = GSPTB_ComputeSortedHarmonics_Original(Ln,Order)

    % Default ordering (backward compatibility)
    if nargin < 2 || isempty(Order)
        Order = 'ascend';
    end

    Order = validatestring(Order,{'ascend','descend'});

    % Check that the operator is approximately symmetric
    tol = 1e-10 * max(1,max(abs(Ln(:))));

    assert(isreal(Ln) && all(isfinite(Ln(:))), ...
        'Graph operator must be real and finite.');

    assert(max(abs(Ln-Ln.'),[],'all') <= tol, ...
        'Graph operator must be symmetric.');

    % Enforce exact numerical symmetry
    Ln = (Ln+Ln.')/2;

    % Eigendecomposition
    [U,Lambda] = eig(Ln);

    % Sort eigenvalues and eigenvectors
    [Lambda,idx] = sort(diag(Lambda),Order);

    U_out = U(:,idx);
    Lambda_out = Lambda;
end