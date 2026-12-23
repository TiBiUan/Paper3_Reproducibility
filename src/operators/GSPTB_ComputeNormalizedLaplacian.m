function [Ln] = GSPTB_ComputeNormalizedLaplacian(A)
% GSPTB_ComputeNormalizedLaplacian - Compute the symmetric
% normalized graph Laplacian.
%
% Syntax:
%   Ln = GSPTB_ComputeNormalizedLaplacian(A)
%
% Description:
%   Constructs the symmetric normalized graph Laplacian:
%
%       Ln = D^(-1/2) * (D-A) * D^(-1/2)
%
%   where D is the diagonal matrix of weighted node degrees.
%
% Inputs:
%   A  - R-by-R real, finite, symmetric, nonnegative weighted
%        adjacency matrix, in single or double precision.
%
% Outputs:
%   Ln - R-by-R symmetric normalized graph Laplacian, up to
%        numerical precision.
%
% Notes:
%   - Node degrees are computed as row sums of A.
%   - Diagonal entries of A are retained when computing node
%     degrees. Although self-connections cancel in D-A, they
%     influence the degree normalization.
%   - For nodes with zero degree, the corresponding inverse
%     square-root degree is set to zero. Such nodes have
%     zero-valued rows and columns in Ln.
%   - For graphs with strictly positive degrees, the operator
%     is mathematically equivalent to:
%
%         Ln = I - D^(-1/2) * A * D^(-1/2)
%
%     The two formulations need not be numerically identical.
%   - No explicit conversion of the input precision is
%     performed.
%   - No explicit symmetrization of the output is performed.
%     Small numerical asymmetries are addressed before
%     eigendecomposition by GSPTB_ComputeSortedHarmonics.
%
% See also:
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeGraphOperator



    %% 1. Input validation

    validateattributes(A,{'single','double'}, ...
        {'2d','square','nonempty','real','finite','nonnegative'}, ...
        mfilename,'A');

    assert(isequal(A,A.'), ...
        'Adjacency matrix must be symmetric.');



    %% 2. Unnormalized graph Laplacian

    % Compute weighted node degrees.
    k = sum(A,2);

    % Construct the diagonal degree matrix.
    D = diag(k);

    % Compute the unnormalized Laplacian.
    L = D - A;



    %% 3. Degree normalization

    % Initialize inverse square-root degrees.
    k_inv_sqrt = zeros(size(k));

    % Compute inverse square-root degrees for nonisolated nodes.
    idx = k > 0;

    k_inv_sqrt(idx) = 1 ./ sqrt(k(idx));

    % Construct the diagonal normalization matrix.
    D_inv_sqrt = diag(k_inv_sqrt);



    %% 4. Symmetric normalized graph Laplacian

    Ln = D_inv_sqrt * L * D_inv_sqrt;
end
