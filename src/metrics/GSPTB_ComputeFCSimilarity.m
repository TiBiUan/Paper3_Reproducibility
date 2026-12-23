function [FCSimilarity,FCDistance] = ...
    GSPTB_ComputeFCSimilarity(FCBase,FCAlt,FCMask)
% GSPTB_ComputeFCSimilarity
%
% Syntax
% ------
%   [FCSimilarity,FCDistance] = ...
%       GSPTB_ComputeFCSimilarity(FCBase,FCAlt)
%
%   [FCSimilarity,FCDistance] = ...
%       GSPTB_ComputeFCSimilarity(FCBase,FCAlt,FCMask)
%
% Description
% -----------
%   Computes the similarity between reference and alternative
%   functional connectivity (FC) matrices using Pearson
%   correlation between their vectorized entries.
%
%   Comparisons are performed independently for each participant,
%   session, filtering direction, spectral cutoff and alternative
%   condition.
%
%   The reference FC matrix is shared across all alternative
%   conditions for a given combination of participant, session,
%   filtering direction and spectral cutoff.
%
% Inputs
% ------
%   FCBase
%       Real single- or double-precision array with dimensions
%
%           R x R x N x NS x ND x NK x 1
%
%       containing the reference FC matrices.
%
%   FCAlt
%       Real single- or double-precision array with dimensions
%
%           R x R x N x NS x ND x NK x C
%
%       containing the alternative FC matrices.
%
%       R  : Number of brain regions.
%       N  : Number of participants.
%       NS : Number of sessions.
%       ND : Number of filtering directions.
%       NK : Number of spectral cutoffs.
%       C  : Number of alternative conditions.
%
%       Both arrays must use identical participant, session,
%       filtering direction and spectral cutoff ordering.
%
%       Trailing singleton dimensions may be omitted.
%
%   FCMask
%       Character vector or scalar string specifying which FC
%       entries are included in the similarity computation:
%
%       'offdiag' : Strict upper triangle (default).
%       'full'    : Upper triangle including the diagonal.
%
%       The terminology is retained from the historical
%       implementation. In particular, 'full' does not include
%       both triangles of the FC matrix.
%
% Outputs
% -------
%   FCSimilarity
%       N x NS x ND x NK x C double-precision array containing
%       Pearson correlations between the selected FC entries.
%
%       Valid similarities lie between -1 and 1.
%
%       Similarities are NaN when fewer than three jointly finite
%       entries are available, or when the correlation denominator
%       is zero.
%
%   FCDistance
%       N x NS x ND x NK x C double-precision array containing
%       one minus the corresponding FC similarities.
%
%       Valid distances lie between 0 and 2.
%
% Notes
% -----
%   All similarity computations are performed in double precision,
%   independently of the precision of the input FC matrices.
%
%   Nonfinite entries are excluded jointly for each reference
%   and alternative FC comparison.
%
%   FC matrices are not symmetrized, normalized or otherwise
%   modified before comparison.
%
%   Pearson correlations are computed explicitly to preserve the
%   numerical conventions of the historical implementation.
%
%   The distance is defined as one minus Pearson correlation.
%   It is a dissimilarity measure, not necessarily a metric
%   satisfying the triangle inequality.
%
%   MATLAB may omit trailing singleton output dimensions when
%   displaying array sizes.
%
% Dependencies
% ------------
%   None beyond base MATLAB.
%
% See also
% --------
%   GSPTB_CompareHarmonicBases
%   GSPTB_CompareStructureFunction
%   GSPTB_ComputeFilteredFC



    %% 1. Default inputs and input validation

    if nargin < 3 || isempty(FCMask)

        FCMask = 'offdiag';
    end

    % Validate the FC arrays.
    ValidateFCArray(FCBase,'FCBase');

    ValidateFCArray(FCAlt,'FCAlt');

    % Validate the FC mask.
    if isstring(FCMask) && isscalar(FCMask)

        FCMask = char(FCMask);
    end

    assert(ischar(FCMask) && isrow(FCMask), ...
        'FCMask must be a character vector or scalar string.');

    assert(strcmpi(FCMask,'offdiag') || ...
        strcmpi(FCMask,'full'), ...
        'FCMask must be offdiag or full.');



    %% 2. Dimensionality of the input arrays

    SizeBase = size(FCBase);

    SizeAlt = size(FCAlt);

    % Restore trailing singleton dimensions.
    SizeBase(end+1:7) = 1;

    SizeAlt(end+1:7) = 1;

    % Verify that the FC matrices are square.
    assert(SizeBase(1) == SizeBase(2), ...
        'Reference FC matrices must be square.');

    assert(SizeAlt(1) == SizeAlt(2), ...
        'Alternative FC matrices must be square.');

    % Verify matching region, participant, session, direction
    % and spectral cutoff dimensions.
    assert(all(SizeBase(1:6) == SizeAlt(1:6)), ...
        ['FCBase and FCAlt must have identical first ' ...
        'six dimensions.']);

    % The reference FC is shared across all alternatives.
    assert(SizeBase(7) == 1, ...
        'FCBase must contain exactly one condition.');

    % Extract the dimensions.
    R = SizeBase(1);

    N = SizeBase(3);

    NS = SizeBase(4);

    ND = SizeBase(5);

    NK = SizeBase(6);

    C = SizeAlt(7);



    %% 3. FC mask and output initialization

    if strcmpi(FCMask,'offdiag')

        Mask = triu(true(R),1);

    else

        Mask = triu(true(R),0);
    end

    % Invalid or undefined similarities remain NaN.
    FCSimilarity = nan(N,NS,ND,NK,C);



    %% 4. Functional connectivity similarity

    for n = 1:N

        for s = 1:NS

            for d = 1:ND

                for k = 1:NK

                    % Extract and vectorize the reference FC.
                    F0 = double(FCBase(:,:,n,s,d,k,1));

                    v0 = F0(Mask);

                    for c = 1:C

                        % Extract and vectorize the alternative FC.
                        F1 = double(FCAlt(:,:,n,s,d,k,c));

                        v1 = F1(Mask);

                        % Retain only jointly finite entries.
                        Valid = isfinite(v0) & isfinite(v1);

                        % At least three entries are required.
                        if nnz(Valid) < 3

                            continue;
                        end

                        % Extract the valid FC entries.
                        a = v0(Valid);

                        b = v1(Valid);

                        % Mean-center the vectors.
                        a = a-mean(a);

                        b = b-mean(b);

                        % Compute the Pearson correlation
                        % denominator.
                        Den = sqrt(sum(a.^2)*sum(b.^2));

                        % Compute the correlation when defined.
                        if Den > 0

                            FCSimilarity(n,s,d,k,c) = ...
                                max(-1,min(1,sum(a.*b)/Den));
                        end
                    end
                end
            end
        end
    end



    %% 5. Functional connectivity distance

    FCDistance = 1-FCSimilarity;
end



%% Local functions

function ValidateFCArray(F,Name)
% Validate the type and dimensionality of an FC array.

    assert((isa(F,'single') || isa(F,'double')) && ...
        isreal(F) && ~isempty(F), ...
        '%s must be a nonempty real single or double array.', ...
        Name);


    assert(ndims(F) <= 7, ...
        '%s must have at most seven dimensions.',Name);
end