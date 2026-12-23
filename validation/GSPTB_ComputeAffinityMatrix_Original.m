function [W,Info] = GSPTB_ComputeAffinityMatrix_Original(A,Kernel,Parameter)
% GSPTB_ComputeAffinityMatrix  Similarity of regional SC profiles.
%
%   W = GSPTB_ComputeAffinityMatrix(A,Kernel)
%   [W,Info] = GSPTB_ComputeAffinityMatrix(A,Kernel,Parameter)
%
%   A         : N-by-N symmetric, nonnegative structural adjacency matrix.
%   Kernel    : 'gaussian', 'cosine', or 'correlation' (also 'pearson').
%   Parameter : For Gaussian, positive multiplier of the median nonzero
%               Euclidean distance between distinct regional profiles.
%               Default: 1. Ignored for cosine/correlation (must be empty).
%
%   Rows of A are regional connectivity profiles. W is symmetric,
%   nonnegative, and has zero diagonal. Negative Pearson correlations
%   are clipped to zero, not shifted or converted to absolute values.
%   Zero-norm or constant profiles have zero similarity to other profiles.
%
%   Info reports Gaussian bandwidth and negative correlation fraction.
%
%   NOTE: This creates a profile-similarity graph, not a reweighted SC.

if nargin < 2 || isempty(Kernel)
    error('Specify a kernel: gaussian, cosine, or correlation.');
end

if nargin < 3
    Parameter = [];
end

% Checks that the input matrix is 2D, square, real-valued, finite-valued
% and with non-negative elements (expected from structural connectivity)
validateattributes(A,{'numeric'}, ...
    {'2d','square','real','finite','nonnegative'},mfilename,'A');

% Converts into double precision
A = double(A);

% Number of regions
n = size(A,1);

assert(n >= 2,'A must have at least two regions.');

% Tolerance level, quantified as a function of the maximum connectivity
tol = 1e-10 * max(1,max(A(:)));

% Checks that the matrix is symmetric using our tolerance level
assert(max(abs(A-A.'),[],'all') <= tol,'A must be symmetric.');

% Makes sure the matrix is exactly symmetric numerically
A = (A+A.')/2;

% Removes diagonal elements
A(1:n+1:end) = 0;

% Lowercase letters
Kernel = lower(char(Kernel));

% Creates a structure that will contain relevant information
Info = struct('Kernel',Kernel,'Bandwidth',NaN, ...
    'MedianDistance',NaN,'NegativeFraction',NaN);

switch Kernel

    % Gaussian kernel, default parameter value = 1
    case 'gaussian'
        if isempty(Parameter)
            Parameter = 1;
        end

        % Ensures we enter a valid parameter
        validateattributes(Parameter,{'numeric'}, ...
            {'scalar','real','finite','positive'},mfilename,'Parameter');

        % Computes the squared Euclidean distance between connectivity values, for
        % each pair of regions
        squaredNorm = sum(A.^2,2);
        D2 = max(0,squaredNorm+squaredNorm.'-2*(A*A.'));

        % Gets the distances themselves, and only retains non-null values
        d = sqrt(D2(triu(true(n),1)));
        d = d(d > 0);

        assert(~isempty(d), ...
            'All connectivity profiles are identical; Gaussian bandwidth is undefined.');

        % Computes median distance
        Info.MedianDistance = median(d);

        % Computes bandwidth as P * median distance
        Info.Bandwidth = Parameter*Info.MedianDistance;

        % Gets the kernel values themselves
        W = exp(-D2/(2*Info.Bandwidth^2));

    % Cosine kernel
    case 'cosine'
        assert(isempty(Parameter), ...
            'Parameter is only supported for Gaussian similarity.');

        % For a connected graph, all connectivity profiles have nonzero norms
        norms = sqrt(sum(A.^2,2));
        valid = norms > 0;

        % Fills only valid rows
        X = zeros(size(A));
        X(valid,:) = A(valid,:)./norms(valid);

        % Gets the dot product (i.e., cosine similarity) between the rows
        W = X*X.';

    % Correlation kernel
    case {'correlation','pearson','spearman'}
        assert(isempty(Parameter), ...
            'Parameter is only supported for Gaussian similarity.');
    
        % Rank connectivity profiles for Spearman correlation
        if strcmp(Kernel,'spearman')
            X = tiedrank(A.').';
        else
            X = A;
        end
    
        % Center and normalize profiles
        X = X-mean(X,2);
        norms = sqrt(sum(X.^2,2));
        valid = norms > 0;
    
        % We cannot normalize rows with only zeros, hence why we explicitly
        % set them to zero
        X(valid,:) = X(valid,:)./norms(valid);
        X(~valid,:) = 0;
    
        % Compute pairwise correlations
        W = X*X.';
    
        % Selects upper triangular elements only
        offdiag = triu(true(n),1);
    
        % Quantifies the fraction of negative-valued edges
        Info.NegativeFraction = nnz(W(offdiag) < -1e-12)/nnz(offdiag);
    
        % Retain positive similarities only
        W = max(W,0);

    otherwise
        error('Unknown kernel: %s',Kernel);
end

% For numerical safeguard, makes sure W is exactly symmetric with zero
% diagonal elements and no negative-valued elements
W = (W+W.')/2;
W(1:n+1:end) = 0;
W = max(W,0);

assert(all(isfinite(W(:))), ...
    'Nonfinite affinity values encountered.');
end
