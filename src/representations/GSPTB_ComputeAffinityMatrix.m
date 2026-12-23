function [W,Info] = GSPTB_ComputeAffinityMatrix(A,Kernel,Parameter)
% GSPTB_ComputeAffinityMatrix - Compute regional SC profile affinities.
%
% Syntax:
%   W = GSPTB_ComputeAffinityMatrix(A,Kernel)
%
%   [W,Info] = GSPTB_ComputeAffinityMatrix(A,Kernel,Parameter)
%
% Description:
%   Constructs an affinity matrix by quantifying pairwise
%   similarities between regional structural connectivity
%   profiles using a selected similarity kernel.
%
% Inputs:
%   A         - Square, symmetric, nonnegative structural
%               adjacency matrix.
%
%   Kernel    - Similarity kernel:
%               'gaussian'
%               'cosine'
%               'pearson' (or 'correlation')
%               'spearman'
%
%   Parameter - Positive multiplier of the median nonzero
%               Euclidean distance between regional profiles
%               for Gaussian similarity.
%               Default: 1.
%               Must be empty or omitted for other kernels.
%
% Outputs:
%   W         - Symmetric, nonnegative affinity matrix with
%               zero diagonal, returned in double precision.
%
%   Info      - Structure containing kernel diagnostics:
%
%               Kernel:
%                   Selected kernel name.
%
%               Bandwidth:
%                   Gaussian bandwidth.
%
%               MedianDistance:
%                   Median nonzero Euclidean distance between
%                   distinct regional profiles.
%
%               NegativeFraction:
%                   Fraction of unique off-diagonal Pearson
%                   or Spearman correlations below -1e-12,
%                   prior to truncation.
%
%               Inapplicable numerical diagnostics are NaN.
%
% Notes:
%   - Structural adjacency matrices are converted to double
%     precision and symmetrized within a numerical tolerance.
%   - Structural diagonal entries are removed before computing
%     regional profile similarities.
%   - Negative Pearson and Spearman correlations are truncated
%     to zero.
%   - Zero-norm profiles receive zero cosine similarity.
%   - Constant profiles receive zero Pearson or Spearman
%     similarity.
%   - Gaussian similarity can be positive for zero-norm
%     profiles. Identical profiles have unit similarity
%     before removal of diagonal entries.
%   - Gaussian bandwidth is undefined when all computed
%     pairwise profile distances are zero.
%   - The resulting affinity graph is a profile-similarity
%     graph, rather than a reweighted structural graph.
%
% Dependencies:
%   Statistics and Machine Learning Toolbox (tiedrank),
%   required only for Spearman similarity.



    %% 1. Input validation and preparation

    if nargin < 2 || isempty(Kernel)

        error(['Specify a kernel: gaussian, cosine, ' ...
               'pearson, correlation, or spearman.']);
    end

    if nargin < 3

        Parameter = [];
    end

    % Validate the structural adjacency matrix.
    validateattributes(A,{'numeric'}, ...
        {'2d','square','real','finite','nonnegative'}, ...
        mfilename,'A');

    % Convert to double precision.
    A = double(A);

    n = size(A,1);

    assert(n >= 2,'A must have at least two regions.');

    % Verify symmetry within a numerical tolerance.
    tol = 1e-10 * max(1,max(A(:)));

    assert(max(abs(A-A.'),[],'all') <= tol, ...
        'A must be symmetric.');

    % Enforce exact symmetry and remove self-connections.
    A = (A+A.')/2;

    A(1:n+1:end) = 0;

    % Standardize the kernel name.
    Kernel = lower(char(Kernel));

    % Initialize kernel diagnostics.
    Info = struct('Kernel',Kernel,'Bandwidth',NaN, ...
        'MedianDistance',NaN,'NegativeFraction',NaN);



    %% 2. Affinity kernel computation

    switch Kernel

        case 'gaussian'

            % Default Gaussian bandwidth multiplier.
            if isempty(Parameter)

                Parameter = 1;
            end

            validateattributes(Parameter,{'numeric'}, ...
                {'scalar','real','finite','positive'}, ...
                mfilename,'Parameter');

            % Compute squared Euclidean profile distances.
            squaredNorm = sum(A.^2,2);

            D2 = max(0,squaredNorm+squaredNorm.'-2*(A*A.'));

            % Retain nonzero distances between distinct regions.
            d = sqrt(D2(triu(true(n),1)));

            d = d(d > 0);

            assert(~isempty(d), ...
                ['All connectivity profiles are identical; ' ...
                 'Gaussian bandwidth is undefined.']);

            % Estimate the Gaussian bandwidth.
            Info.MedianDistance = median(d);

            Info.Bandwidth = Parameter*Info.MedianDistance;

            % Compute Gaussian affinities.
            W = exp(-D2/(2*Info.Bandwidth^2));

        case 'cosine'

            assert(isempty(Parameter), ...
                'Parameter is only supported for Gaussian similarity.');

            % Identify profiles with nonzero Euclidean norms.
            norms = sqrt(sum(A.^2,2));

            valid = norms > 0;

            % Normalize valid profiles.
            X = zeros(size(A));

            X(valid,:) = A(valid,:)./norms(valid);

            % Compute cosine similarities.
            W = X*X.';

        case {'correlation','pearson','spearman'}

            assert(isempty(Parameter), ...
                'Parameter is only supported for Gaussian similarity.');

            % Rank profiles for Spearman similarity.
            if strcmp(Kernel,'spearman')

                X = tiedrank(A.').';

            else

                X = A;
            end

            % Center and normalize nonconstant profiles.
            X = X-mean(X,2);

            norms = sqrt(sum(X.^2,2));

            valid = norms > 0;

            X(valid,:) = X(valid,:)./norms(valid);

            X(~valid,:) = 0;

            % Compute pairwise correlations.
            W = X*X.';

            % Quantify negative correlations before truncation.
            offdiag = triu(true(n),1);

            Info.NegativeFraction = ...
                nnz(W(offdiag) < -1e-12)/nnz(offdiag);

            % Retain nonnegative similarities.
            W = max(W,0);

        otherwise

            error('Unknown kernel: %s',Kernel);
    end



    %% 3. Output preparation

    % Enforce exact symmetry, zero diagonal and nonnegativity.
    W = (W+W.')/2;

    W(1:n+1:end) = 0;

    W = max(W,0);

    assert(all(isfinite(W(:))), ...
        'Nonfinite affinity values encountered.');
end
