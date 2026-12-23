function Stats = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest,Alpha)
% GSPTB_CompareCurves
%
% Compare paired performance curves using normalized
% area under the curve and corrected resampling
% inference.
%
% SYNTAX
%
%   Stats = GSPTB_CompareCurves( ...
%       X,A,B,NumTrain,NumTest)
%
%   Stats = GSPTB_CompareCurves( ...
%       X,A,B,NumTrain,NumTest,Alpha)
%
% DESCRIPTION
%
%   Computes the normalized area under the curve
%   (AUC) for two sets of paired performance curves
%   evaluated on a common integration grid.
%
%   Each column of A and B corresponds to one
%   resampling iteration. Each row corresponds to
%   one integration coordinate in X.
%
%   Normalized AUC is computed independently for
%   each curve using trapezoidal integration:
%
%       AUC = trapz(X,Y)/(X(end)-X(1)).
%
%   The resulting paired AUC measurements are
%   compared using a two-sided corrected resampled
%   t-test.
%
%   The paired difference is defined as:
%
%       AUCDifference = AUCB-AUCA.
%
%   Positive differences indicate higher integrated
%   performance for B relative to A.
%
% INPUTS
%
%   X
%       Real, finite numeric vector containing K
%       strictly increasing integration coordinates.
%
%       At least two coordinates are required.
%
%       Row and column vectors are supported.
%
%   A
%       Real, finite single- or double-precision
%       matrix of size K x M containing reference
%       performance curves.
%
%   B
%       Real, finite single- or double-precision
%       matrix of size K x M containing alternative
%       performance curves.
%
%       A and B must have identical dimensions.
%
%       At least two resampling iterations are
%       required.
%
%   NumTrain
%       Real, finite, positive integer vector
%       containing the training sample size for
%       each resampling iteration.
%
%   NumTest
%       Real, finite, positive integer vector
%       containing the test sample size for each
%       resampling iteration.
%
%       NumTrain and NumTest must contain M elements.
%
%   Alpha
%       Significance level for the two-sided
%       corrected confidence interval.
%
%       Default: 0.05.
%
% OUTPUTS
%
%   Stats
%       Scalar structure containing all fields
%       returned by GSPTB_CorrectedResampledTTest:
%
%           NumSplits
%           MeanA
%           MeanB
%           MeanDifference
%           StdDifference
%           VarianceDifference
%           Correction
%           SE
%           T
%           DF
%           P
%           CI
%           Alpha
%           CorrectionInfo
%
%       These fields describe the paired normalized
%       AUC measurements.
%
%       Additional fields:
%
%       AUCA
%           M x 1 vector containing normalized AUC
%           measurements for the reference curves.
%
%           Precision follows the input A.
%
%       AUCB
%           M x 1 vector containing normalized AUC
%           measurements for the alternative curves.
%
%           Precision follows the input B.
%
%       AUCDifference
%           M x 1 double-precision vector containing
%           paired normalized AUC differences,
%           computed as double(AUCB)-double(AUCA).
%
%       X
%           K x 1 double-precision vector containing
%           the integration coordinates.
%
%       NumCutoffs
%           Number of integration coordinates.
%
%       IntegrationBounds
%           Two-element row vector containing the
%           first and last integration coordinates.
%
%       IntegrationRange
%           Difference between the last and first
%           integration coordinates.
%
% NOTES
%
%   - A and B must be evaluated on the same
%     integration grid.
%
%   - The function does not interpolate curves or
%     automatically modify the integration interval.
%
%   - The integration interval must be explicitly
%     selected by the calling routine.
%
%   - Missing and nonfinite curve values are rejected.
%
%   - Resampling iterations must correspond between
%     A, B, NumTrain, and NumTest.
%
%   - Any exclusion of resampling iterations must
%     be performed explicitly by the calling routine.
%
%   - AUC computations preserve the precision of
%     their respective input curve matrices.
%
%   - Paired AUC differences and statistical
%     inference are computed in double precision.
%
%   - No multiple-comparison correction is performed.
%
%   - No minimum effect-size threshold is applied.
%
% DEPENDENCIES
%
%   GSPTB_ComputeNormalizedAUC
%
%   GSPTB_CorrectedResampledTTest
%
%   Indirect dependencies:
%
%       GSPTB_ComputeResamplingCorrection
%
%       Statistics and Machine Learning Toolbox.
%
% SEE ALSO
%
%   GSPTB_ComputeNormalizedAUC,
%   GSPTB_CorrectedResampledTTest,
%   GSPTB_ComputeResamplingCorrection,
%   GSPTB_HolmCorrection.



    %% 1. Input validation
    
    narginchk(5,6);
    
    validateattributes(X,{'numeric'}, ...
        {'real','vector','finite','nonempty'}, ...
        mfilename,'X',1);
    
    assert(numel(X) >= 2, ...
        'At least two integration coordinates are required.');
    
    X = double(X(:));
    
    assert(all(diff(X) > 0), ...
        'Integration coordinates must be strictly increasing.');
    
    IntegrationRange = X(end)-X(1);
    
    assert(isfinite(IntegrationRange) && ...
        IntegrationRange > 0, ...
        'Integration range must be finite and positive.');
    
    validateattributes(A,{'single','double'}, ...
        {'real','2d','finite','nonempty'}, ...
        mfilename,'A',2);
    
    validateattributes(B,{'single','double'}, ...
        {'real','2d','finite','nonempty'}, ...
        mfilename,'B',3);
    
    assert(isequal(size(A),size(B)), ...
        'Performance curve matrices must have equal sizes.');
    
    assert(size(A,1) == numel(X), ...
        'Curve rows must match the integration coordinates.');
    
    NumCutoffs = numel(X);
    
    NumSplits = size(A,2);
    
    assert(NumSplits >= 2, ...
        'At least two paired resampling iterations are required.');
    
    assert(numel(NumTrain) == NumSplits && ...
        numel(NumTest) == NumSplits, ...
        'Partition sizes must match the resampling iterations.');
    
    if nargin < 6 || isempty(Alpha)
        Alpha = 0.05;
    end
    
    
    
    %% 2. Normalized AUC computation
    
    AUCA = GSPTB_ComputeNormalizedAUC(X,A,1);
    
    AUCB = GSPTB_ComputeNormalizedAUC(X,B,1);
    
    % Standardize the AUC vectors to column orientation
    % without modifying their numerical precision.
    
    AUCA = AUCA(:);
    
    AUCB = AUCB(:);
    
    assert(numel(AUCA) == NumSplits && ...
        numel(AUCB) == NumSplits, ...
        'Unexpected normalized AUC dimensions.');
    
    assert(all(isfinite(AUCA)) && ...
        all(isfinite(AUCB)), ...
        'Normalized AUC measurements must be finite.');
    
    
    
    %% 3. Corrected paired statistical inference
    
    Stats = GSPTB_CorrectedResampledTTest( ...
        AUCA,AUCB,NumTrain,NumTest,Alpha);
    
    
    
    %% 4. Additional output fields
    
    Stats.AUCA = AUCA;
    
    Stats.AUCB = AUCB;
    
    Stats.AUCDifference = double(AUCB)-double(AUCA);
    
    Stats.X = X;
    
    Stats.NumCutoffs = NumCutoffs;
    
    Stats.IntegrationBounds = [X(1),X(end)];
    
    Stats.IntegrationRange = IntegrationRange;
end