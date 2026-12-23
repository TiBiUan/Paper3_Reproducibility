function [G,Info] = GSPTB_ComputeGraphOperator(A,Method,Alpha)
% GSPTB_ComputeGraphOperator - Construct a symmetric graph
% shift operator from a weighted adjacency matrix.
%
% Syntax:
%   G = GSPTB_ComputeGraphOperator(A,Method)
%
%   [G,Info] = GSPTB_ComputeGraphOperator(A,Method,Alpha)
%
% Description:
%   Constructs a graph operator and specifies the associated
%   eigenvalue ordering convention for spectral analysis.
%
% Inputs:
%   A      - R-by-R real, finite, symmetric, nonnegative
%            adjacency matrix in single or double precision.
%
%   Method - Graph operator:
%
%            'laplacian':
%                Unnormalized graph Laplacian.
%
%                G = D-A
%
%            'normalized':
%                Symmetric normalized graph Laplacian.
%
%                G = I-D^(-1/2)*A*D^(-1/2)
%
%            'adjacency':
%                Weighted adjacency matrix.
%
%                G = A
%
%            'modularity':
%                Newman-Girvan modularity matrix.
%
%                G = A-d*d'/sum(d)
%
%            'diffusion':
%                Symmetric diffusion operator.
%
%                W = D^(-Alpha)*A*D^(-Alpha)
%                q = sum(W,2)
%                Q = diag(q)
%                G = Q^(-1/2)*W*Q^(-1/2)
%
%            Here, d = sum(A,2) and D = diag(d).
%
%   Alpha  - Diffusion density-normalization parameter,
%            between zero and one.
%            Default: 0.
%            Used computationally only for 'diffusion',
%            but validated and stored for all operators.
%
% Outputs:
%   G      - R-by-R real, symmetric graph operator.
%
%   Info   - Structure containing operator metadata:
%
%            Method - Selected graph operator.
%            Alpha  - Density-normalization parameter.
%            Degree - Weighted degree vector of A.
%            Order  - Eigenvalue ordering convention:
%                     'ascend' for Laplacian operators;
%                     'descend' for adjacency, modularity,
%                     and diffusion operators.
%
%            Additional fields for diffusion:
%
%            DiffusionDegree
%                Weighted degree vector q of the
%                density-normalized affinity matrix W.
%
%            RightEigenvectorScale
%                Element-wise scaling factors q.^(-1/2)
%                for recovering the right eigenvectors of
%                the corresponding Markov operator.
%
% Notes:
%   - Input symmetry is checked within a numerical tolerance
%     of 1e-10*max(1,max(abs(A(:)))).
%   - The input adjacency matrix is explicitly symmetrized.
%   - Diagonal entries of A are retained for all operators.
%   - Self-connections cancel in the unnormalized Laplacian,
%     but generally influence the other operators.
%   - Normalized Laplacian and diffusion operators require
%     strictly positive weighted node degrees. Graph
%     connectivity is not required.
%   - The modularity operator requires a strictly positive
%     sum of weighted degrees.
%   - Eigenvalue ordering is algebraic, not based on
%     eigenvalue magnitude. Its interpretation is specific
%     to the selected graph operator.
%   - The diffusion operator is the symmetric conjugate of
%     the row-stochastic Markov operator P = Q^(-1)*W.
%   - If U contains eigenvectors of the symmetric diffusion
%     operator, the corresponding right eigenvectors of P
%     can be obtained as diag(q.^(-1/2))*U.
%   - For Alpha = 0, the symmetric diffusion operator is
%     mathematically equivalent to I minus the symmetric
%     normalized Laplacian.
%   - Diffusion-time-dependent eigenvalue weighting is not
%     performed by this function.
%   - The output operator is explicitly symmetrized to
%     eliminate numerical asymmetry before eigendecomposition.
%
% See also:
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics



    %% 1. Input validation and preparation

    % Default diffusion density-normalization parameter.
    if nargin < 3 || isempty(Alpha)

        Alpha = 0;
    end

    % Validate the adjacency matrix.
    validateattributes(A,{'single','double'}, ...
        {'2d','square','nonempty','real','finite','nonnegative'});

    % Standardize and validate the operator name.
    Method = validatestring(lower(Method), ...
        {'laplacian','normalized','adjacency', ...
         'modularity','diffusion'});

    % Validate the diffusion parameter.
    validateattributes(Alpha,{'numeric'}, ...
        {'scalar','real','finite','>=',0,'<=',1});

    % Verify symmetry within a numerical tolerance.
    tol = 1e-10 * max(1,max(abs(A(:))));

    assert(max(abs(A-A.'),[],'all') <= tol, ...
        'Adjacency matrix must be symmetric.');

    % Enforce exact symmetry while retaining self-connections.
    A = (A+A.')/2;

    % Number of regions.
    R = size(A,1);

    % Weighted node degrees.
    d = sum(A,2);



    %% 2. Operator metadata

    Info = struct();

    Info.Method = Method;

    Info.Alpha = Alpha;

    Info.Degree = d;



    %% 3. Graph operator construction

    switch Method

        case 'laplacian'

            % Unnormalized graph Laplacian.
            G = diag(d)-A;

            % Ascending eigenvalue ordering.
            Info.Order = 'ascend';

        case 'normalized'

            % Require strictly positive weighted degrees.
            assert(all(d>0), ...
                'Normalized Laplacian requires positive degrees.');

            % Symmetric normalized graph Laplacian.
            invsqrt = 1./sqrt(d);

            G = eye(R)-(invsqrt.*A).*invsqrt.';

            % Ascending eigenvalue ordering.
            Info.Order = 'ascend';

        case 'adjacency'

            % Weighted adjacency operator.
            G = A;

            % Descending algebraic eigenvalue ordering.
            Info.Order = 'descend';

        case 'modularity'

            % Sum of weighted node degrees.
            m2 = sum(d);

            assert(m2>0,'Graph has no edges.');

            % Newman-Girvan modularity operator.
            G = A-(d*d.')/m2;

            % Descending algebraic eigenvalue ordering.
            Info.Order = 'descend';

        case 'diffusion'

            % Require strictly positive weighted degrees.
            assert(all(d>0), ...
                'Diffusion operator requires positive degrees.');

            % Anisotropic density normalization.
            scale = d.^(-Alpha);

            W = (scale.*A).*scale.';

            % Weighted degrees of the normalized affinity.
            q = sum(W,2);

            assert(all(q>0), ...
                'Diffusion normalization produced zero degrees.');

            % Symmetric conjugate of the Markov operator.
            invsqrt = 1./sqrt(q);

            G = (invsqrt.*W).*invsqrt.';

            % Store diffusion degrees.
            Info.DiffusionDegree = q;

            % Descending algebraic eigenvalue ordering.
            Info.Order = 'descend';

            % Scaling factors for recovering the right
            % eigenvectors of the Markov operator.
            Info.RightEigenvectorScale = invsqrt;
    end



    %% 4. Output preparation

    % Enforce exact numerical symmetry.
    G = (G+G.')/2;

    % Verify that the operator contains finite values.
    assert(all(isfinite(G(:)),'all'), ...
        'Graph operator contains nonfinite values.');
end
