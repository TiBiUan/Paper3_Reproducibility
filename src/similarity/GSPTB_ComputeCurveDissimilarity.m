function D = GSPTB_ComputeCurveDissimilarity(Y,Metric)
% GSPTB_ComputeCurveDissimilarity
%
% Syntax
% ------
%   D = GSPTB_ComputeCurveDissimilarity(Y)
%
%   D = GSPTB_ComputeCurveDissimilarity(Y,Metric)
%
% Description
% -----------
%   Compute pairwise dissimilarities between curves
%   evaluated at common sampling positions.
%
%   Two dissimilarity measures are supported:
%
%       - Mean absolute difference (MAD).
%       - One minus Spearman rank correlation.
%
%   All computations are performed in double precision.
%   The resulting dissimilarity matrix is symmetric,
%   nonnegative and has an exact zero diagonal.
%
% Inputs
% ------
%   Y
%       N-by-C real, finite, single- or double-precision
%       matrix containing C curves evaluated at N
%       common sampling positions.
%
%       At least two sampling positions and one curve
%       are required.
%
%       Each column represents one curve.
%
%   Metric
%       Character vector or string scalar specifying
%       the dissimilarity measure:
%
%           'mad'
%               Mean absolute difference.
%
%           'spearman'
%               One minus Spearman rank correlation.
%
%       Metric names are case-insensitive.
%
%       Default: 'mad'.
%
% Outputs
% -------
%   D
%       C-by-C double-precision dissimilarity matrix.
%
%       D(i,j) contains the dissimilarity between
%       columns i and j of Y.
%
%       The theoretical dissimilarity ranges are:
%
%           MAD:       [0,Inf)
%           Spearman:  [0,2]
%
% Notes
% -----
%   - Sampling positions must correspond across curves.
%   - All sampling positions receive equal weight.
%   - No interpolation or spectral weighting is applied.
%   - Missing and infinite values are not supported.
%   - Constant curves are supported for MAD but rejected
%     for Spearman dissimilarity.
%   - Tied ranks are handled by MATLAB's Spearman
%     correlation implementation.
%   - Distinct curves with zero dissimilarity are
%     retained as separate observations.
%   - Spearman dissimilarity is not generally a metric.
%   - Neither supported dissimilarity is guaranteed
%     to be Euclidean.
%   - Small negative Spearman dissimilarities caused
%     by numerical rounding are clipped to zero.
%   - Numerical overflow is rejected.
%
% Dependencies
% ------------
%   MATLAB built-in functions.
%
%   Statistics and Machine Learning Toolbox:
%       corr (Spearman dissimilarity only).
%
% See also
% --------
%   corr
%   pdist
%   squareform
%   cmdscale



    %% 1. Input validation and defaults

    if nargin < 2 || isempty(Metric)

        Metric = 'mad';
    end

    validateattributes(Y,{'single','double'}, ...
        {'real','finite','nonempty','2d','nonsparse'});

    assert(size(Y,1) >= 2, ...
        'At least two sampling positions are required.');

    assert(size(Y,2) >= 1, ...
        'At least one curve is required.');

    assert((ischar(Metric) && isrow(Metric)) || ...
        (isstring(Metric) && isscalar(Metric)), ...
        'Metric must be a character vector or string scalar.');

    Metric = lower(string(Metric));

    assert(~ismissing(Metric) && ...
        ismember(Metric,["mad","spearman"]), ...
        'Unsupported curve dissimilarity metric.');



    %% 2. Initialize dissimilarity matrix

    Y = double(Y);

    NumCurves = size(Y,2);

    D = zeros(NumCurves,NumCurves);



    %% 3. Compute pairwise curve dissimilarities

    switch Metric


        %% 3.1. Mean absolute difference

        case "mad"

            for i = 1:NumCurves-1

                D(i,i+1:NumCurves) = mean(abs( ...
                    Y(:,i)-Y(:,i+1:NumCurves)),1);
            end

            D = D+D';


        %% 3.2. Spearman dissimilarity

        case "spearman"

            IsConstant = all(Y == Y(1,:),1);

            assert(~any(IsConstant), ...
                'Spearman undefined for constant curves.');

            Rho = corr(Y,'Type','Spearman');

            assert(all(isfinite(Rho(:))), ...
                'Nonfinite Spearman correlations.');

            D = max(0,1-Rho);

            D = (D+D')/2;
    end



    %% 4. Enforce dissimilarity matrix conventions

    D(1:NumCurves+1:end) = 0;

    assert(all(isfinite(D(:))), ...
        'Nonfinite curve dissimilarities.');

    assert(all(D(:) >= 0), ...
        'Negative curve dissimilarities.');

    assert(isequal(D,D'), ...
        'The dissimilarity matrix must be symmetric.');
end