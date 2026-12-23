function [Ln] = GSPTB_ComputeNormalizedLaplacian_Original(A)
%GSPTB_COMPUTENORMALIZEDLAPLACIAN Compute the symmetric normalized graph Laplacian.
%
%   Ln = GSPTB_ComputeNormalizedLaplacian(A)
%
%   Description
%   -----------
%   Compute the symmetric normalized graph Laplacian.
%
%   Inputs
%   ------
%   A
%       R-by-R weighted adjacency matrix.
%
%   Outputs
%   -------
%   Ln
%       R-by-R symmetric normalized Laplacian.
%
%   API status
%   ----------
%   Public.
%
%   See also
%   GSPTB_ComputeSortedHarmonics

    k = sum(A,2);
    D = diag(k);

    % Standard Laplacian
    L = D - A;

    % Inverse square-root degree
    k_inv_sqrt = zeros(size(k));

    idx = k > 0;
    k_inv_sqrt(idx) = 1 ./ sqrt(k(idx));

    D_inv_sqrt = diag(k_inv_sqrt);

    % Normalized Laplacian
    Ln = D_inv_sqrt * L * D_inv_sqrt;
end