function [G,Info] = GSPTB_ComputeGraphOperator_Original(A,Method,Alpha)
%GSPTB_COMPUTEGRAPHOPERATOR Construct a graph shift operator.
%
%   [G,Info] = GSPTB_ComputeGraphOperator(A,Method,Alpha)
%
%   Inputs
%   ------
%   A
%       R-by-R symmetric, nonnegative adjacency matrix.
%
%   Method
%       'laplacian'  : Unnormalized Laplacian
%       'normalized' : Symmetric normalized Laplacian
%       'adjacency'  : Adjacency matrix
%       'modularity' : Newman-Girvan modularity matrix
%       'diffusion'  : Symmetric diffusion operator
%
%   Alpha
%       Diffusion density-normalization parameter.
%       Default: 0. Only used for 'diffusion'.
%
%   Outputs
%   -------
%   G
%       Real symmetric graph operator.
%
%   Info
%       Metadata and normalization factors.

    % Alpha is only used for diffusion embedding
    if nargin < 3 || isempty(Alpha)
        Alpha = 0;
    end

    validateattributes(A,{'numeric'}, ...
        {'2d','square','real','finite','nonnegative'});

    Method = validatestring(lower(Method), ...
        {'laplacian','normalized','adjacency', ...
         'modularity','diffusion'});

    validateattributes(Alpha,{'numeric'}, ...
        {'scalar','real','finite','>=',0,'<=',1});

    % Verifies that A is symmetric with self-defined tolerance
    tol = 1e-10 * max(1,max(abs(A(:))));

    assert(max(abs(A-A.'),[],'all') <= tol, ...
        'Adjacency matrix must be symmetric.');

    % Removes numerical asymmetry and self-loops
    A = (A+A.')/2;
    %A(1:size(A,1)+1:end) = 0;

    % Number of regions
    R = size(A,1);

    % Degree vector (R x 1)
    d = sum(A,2);

    % Contains the details for which approach is used
    Info = struct();
    Info.Method = Method;
    Info.Alpha = Alpha;
    Info.Degree = d;

    switch Method


        case 'laplacian'

            % Our GSO here is the unnormalized Laplacian, D - A
            G = diag(d)-A;

            % Order specifies how to interpret the eigenvalues; here,
            % ascending eigenvalues mean increasing graph frequency
            Info.Order = 'ascend';

        case 'normalized'

            % We demand that the graph be fully connected
            assert(all(d>0), ...
                'Normalized Laplacian requires positive degrees.');

            % Normalized Laplacian
            invsqrt = 1./sqrt(d);
            G = eye(R)-(invsqrt.*A).*invsqrt.';

            Info.Order = 'ascend';

        case 'adjacency'

            G = A;

            % Here, we have the opposite meaning for eigenvalues
            Info.Order = 'descend';

        case 'modularity'

            % Full sum of degrees
            m2 = sum(d);

            assert(m2>0,'Graph has no edges.');

            % Definition of modularity
            G = A-(d*d.')/m2;

            Info.Order = 'descend';

        case 'diffusion'

            assert(all(d>0), ...
                'Diffusion operator requires positive degrees.');

            % Anisotropic density normalization
            scale = d.^(-Alpha);
            W = (scale.*A).*scale.';

            % Degrees of the normalized affinity
            q = sum(W,2);

            assert(all(q>0), ...
                'Diffusion normalization produced zero degrees.');

            % Symmetric conjugate of the Markov operator
            invsqrt = 1./sqrt(q);
            G = (invsqrt.*W).*invsqrt.';

            Info.DiffusionDegree = q;

            Info.Order = 'descend';

            % Right eigenvectors of the Markov operator
            % can be recovered as diag(q.^(-1/2))*U.
            Info.RightEigenvectorScale = invsqrt;
    end

    % Enforce exact numerical symmetry
    G = (G+G.')/2;

    assert(all(isfinite(G(:)),'all'), ...
        'Graph operator contains nonfinite values.');
end
