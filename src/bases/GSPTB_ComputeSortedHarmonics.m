function [U_out,Lambda_out] = GSPTB_ComputeSortedHarmonics(Ln,Order)
% GSPTB_ComputeSortedHarmonics - Compute an ordered orthonormal
% harmonic basis from a symmetric graph operator.
%
% Syntax:
%   U_out = GSPTB_ComputeSortedHarmonics(Ln)
%
%   [U_out,Lambda_out] = GSPTB_ComputeSortedHarmonics(Ln,Order)
%
% Description:
%   Computes the eigendecomposition of a real symmetric
%   graph operator and orders its eigenvectors according
%   to their associated eigenvalues.
%
% Inputs:
%   Ln    - R-by-R real, finite, symmetric graph operator,
%           in single or double precision.
%
%           Despite its historical name, Ln can represent
%           any real symmetric graph operator, including
%           Laplacian, adjacency, modularity, and symmetric
%           diffusion operators.
%
%   Order - Algebraic eigenvalue ordering:
%           'ascend'  - Ascending eigenvalues (default).
%           'descend' - Descending eigenvalues.
%
% Outputs:
%   U_out      - R-by-R orthonormal harmonic basis.
%                Each column is an eigenvector of Ln.
%
%   Lambda_out - R-by-1 vector of ordered eigenvalues.
%                Lambda_out(k) corresponds to U_out(:,k).
%
% Notes:
%   - The input operator need not be positive semidefinite.
%     Negative matrix entries and eigenvalues are permitted.
%   - Input symmetry is checked within a numerical tolerance
%     of 1e-10*max(1,max(abs(Ln(:)))).
%   - The operator is explicitly symmetrized before
%     eigendecomposition to eliminate numerical asymmetry.
%   - Eigenvalues are sorted algebraically, not according
%     to their absolute magnitudes.
%   - Ascending ordering is conventionally used for
%     Laplacian operators. Other operators may require
%     descending ordering.
%   - No eigenvector sign standardization is performed.
%     Eigenvector signs are inherently arbitrary.
%   - For repeated eigenvalues, the individual eigenvectors
%     are not uniquely defined. Any orthonormal basis of
%     the corresponding eigenspace is mathematically valid.
%   - Spectral projectors are invariant to eigenvector sign
%     changes and to rotations within fully retained
%     degenerate eigenspaces.
%   - Filters whose boundaries intersect degenerate or
%     nearly degenerate eigenspaces may exhibit sensitivity
%     to the numerical eigenbasis.
%   - Numerical eigenvectors may differ across MATLAB
%     versions, eigensolvers, and computational platforms.
%
% See also:
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeGraphOperator



    %% 1. Input validation

    validateattributes(Ln,{'single','double'}, ...
        {'2d','square','nonempty','real','finite'}, ...
        mfilename,'Ln');

    % Default ordering for backward compatibility.
    if nargin < 2 || isempty(Order)

        Order = 'ascend';
    end

    % Validate the eigenvalue ordering convention.
    Order = validatestring(Order,{'ascend','descend'});


    
    %% 2. Operator preparation

    % Verify symmetry within a numerical tolerance.
    tol = 1e-10 * max(1,max(abs(Ln(:))));

    assert(max(abs(Ln-Ln.'),[],'all') <= tol, ...
        'Graph operator must be symmetric.');

    % Enforce exact numerical symmetry before decomposition.
    Ln = (Ln+Ln.')/2;



    %% 3. Eigendecomposition

    [U,Lambda] = eig(Ln);



    %% 4. Harmonic ordering

    % Sort eigenvalues algebraically.
    [Lambda,idx] = sort(diag(Lambda),Order);

    % Reorder eigenvectors consistently with eigenvalues.
    U_out = U(:,idx);

    Lambda_out = Lambda;
end
