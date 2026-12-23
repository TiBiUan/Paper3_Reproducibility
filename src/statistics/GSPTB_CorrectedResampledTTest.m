function Stats = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,Alpha)
% GSPTB_CorrectedResampledTTest
%
% Perform a two-sided corrected resampled t-test
% comparing paired performance measurements.
%
% SYNTAX
%
%   Stats = GSPTB_CorrectedResampledTTest( ...
%       A,B,NumTrain,NumTest)
%
%   Stats = GSPTB_CorrectedResampledTTest( ...
%       A,B,NumTrain,NumTest,Alpha)
%
% DESCRIPTION
%
%   Computes paired differences between two sets of
%   performance measurements obtained using identical
%   resampling partitions:
%
%       Differences = B-A.
%
%   The variance of the mean paired difference is
%   estimated using the corrected resampling multiplier:
%
%       Correction = 1/M + mean(NumTest./NumTrain),
%
%   where M is the number of resampling iterations.
%
%   The corrected standard error is:
%
%       SE = sqrt(Correction*var(Differences,0)).
%
%   The corresponding t-statistic is evaluated against
%   a Student's t-distribution with M-1 degrees of
%   freedom.
%
%   Two-sided unadjusted p-values and approximate
%   corrected confidence intervals are returned.
%
% INPUTS
%
%   A
%       Real, finite single- or double-precision vector
%       containing reference performance measurements.
%
%   B
%       Real, finite single- or double-precision vector
%       containing alternative performance measurements.
%
%       A and B must contain the same number of paired
%       observations, with at least two observations.
%
%   NumTrain
%       Real, finite, positive integer vector containing
%       the training sample size for each observation.
%
%   NumTest
%       Real, finite, positive integer vector containing
%       the test sample size for each observation.
%
%       NumTrain and NumTest must contain the same
%       number of elements as A and B.
%
%   Alpha
%       Significance level for the two-sided confidence
%       interval, strictly between zero and one.
%
%       Default: 0.05.
%
% OUTPUTS
%
%   Stats
%       Scalar structure containing:
%
%       NumSplits
%           Number of paired resampling observations.
%
%       MeanA
%           Mean reference performance.
%
%       MeanB
%           Mean alternative performance.
%
%       MeanDifference
%           Mean paired difference, B-A.
%
%       StdDifference
%           Sample standard deviation of paired
%           differences, using M-1 normalization.
%
%       VarianceDifference
%           Sample variance of paired differences,
%           using M-1 normalization.
%
%       Correction
%           Corrected resampling variance multiplier.
%
%       SE
%           Corrected standard error.
%
%       T
%           Corrected t-statistic.
%
%       DF
%           Degrees of freedom.
%
%       P
%           Two-sided unadjusted p-value.
%
%       CI
%           Two-element row vector containing the lower
%           and upper corrected confidence limits.
%
%       Alpha
%           Confidence interval significance level.
%
%       CorrectionInfo
%           Diagnostic information returned by
%           GSPTB_ComputeResamplingCorrection.
%
% NOTES
%
%   - Positive differences indicate higher performance
%     for B relative to A.
%
%   - Row and column vectors are both supported.
%
%   - All statistical computations are performed in
%     double precision.
%
%   - Missing and nonfinite observations are rejected.
%     Any observation selection must be performed by
%     the calling routine, consistently across A, B,
%     NumTrain, and NumTest.
%
%   - A and B must correspond to identical resampling
%     partitions and observation ordering.
%
%   - For identically zero differences, T = 0 and
%     P = 1.
%
%   - For constant nonzero differences, T is signed
%     infinity and P = 0.
%
%   - Zero-variance cases use limiting conventions
%     rather than ordinary nondegenerate t-tests.
%
%   - No multiple-comparison correction is performed.
%
%   - The variance correction and associated inference
%     remain approximate because resampling iterations
%     are statistically dependent.
%
% DEPENDENCIES
%
%   GSPTB_ComputeResamplingCorrection
%
%   Statistics and Machine Learning Toolbox:
%       tcdf, tinv.
%
% SEE ALSO
%
%   GSPTB_ComputeResamplingCorrection,
%   GSPTB_HolmCorrection,
%   GSPTB_CompareCurves.



    %% 1. Input validation
    
    narginchk(4,5);
    
    validateattributes(A,{'single','double'}, ...
        {'real','vector','finite','nonempty'}, ...
        mfilename,'A',1);
    
    validateattributes(B,{'single','double'}, ...
        {'real','vector','finite','nonempty'}, ...
        mfilename,'B',2);
    
    assert(numel(A) == numel(B), ...
        'Performance vectors must have equal lengths.');
    
    assert(numel(A) >= 2, ...
        'At least two paired observations are required.');
    
    assert(numel(NumTrain) == numel(A) && ...
        numel(NumTest) == numel(A), ...
        'Partition sizes must match the paired observations.');
    
    if nargin < 5 || isempty(Alpha)
        Alpha = 0.05;
    end
    
    validateattributes(Alpha,{'numeric'}, ...
        {'real','scalar','finite','>',0,'<',1}, ...
        mfilename,'Alpha',5);
    
    Alpha = double(Alpha);
    
    
    
    %% 2. Paired differences
    
    A = double(A(:));
    
    B = double(B(:));
    
    NumSplits = numel(A);
    
    Differences = B-A;
    
    assert(all(isfinite(Differences)), ...
        'Paired differences must be finite.');
    
    MeanA = mean(A);
    
    MeanB = mean(B);
    
    MeanDifference = mean(Differences);
    
    % Explicitly identify constant paired differences.
    % This avoids spurious nonzero variance caused by
    % floating-point mean estimation.
    
    if all(Differences == Differences(1))
    
        MeanDifference = Differences(1);
    
        VarianceDifference = 0;
    
    else
    
        VarianceDifference = var(Differences,0);
    end
    
    assert(all(isfinite([MeanA,MeanB,MeanDifference])), ...
        'Performance means must be finite.');
    
    assert(isfinite(VarianceDifference) && ...
        VarianceDifference >= 0, ...
        'Paired difference variance must be finite.');
    
    assert(VarianceDifference > 0 || ...
        all(Differences == Differences(1)), ...
        'Nonconstant paired difference variance underflowed.');
    
    StdDifference = sqrt(VarianceDifference);
    
    
    
    %% 3. Resampling correction
    
    [Correction,CorrectionInfo] = ...
        GSPTB_ComputeResamplingCorrection( ...
            NumTrain,NumTest);
    
    SE = sqrt(Correction)*StdDifference;
    
    assert(isfinite(SE), ...
        'Corrected standard error must be finite.');
    
    assert(SE > 0 || VarianceDifference == 0, ...
        'Corrected standard error underflowed.');
    
    DF = NumSplits-1;
    
    
    
    %% 4. Corrected statistical inference
    
    if VarianceDifference == 0
    
        % Degenerate comparison with constant differences.
    
        if MeanDifference == 0
    
            T = 0;
    
            P = 1;
    
        else
    
            T = sign(MeanDifference)*Inf;
    
            P = 0;
        end
    
        CI = [MeanDifference,MeanDifference];
    
    else
    
        % Corrected resampled t-statistic.
    
        T = MeanDifference/SE;
    
        % Evaluate the lower tail directly to avoid
        % cancellation for large absolute t-statistics.
        P = 2*tcdf(-abs(T),DF);
    
        % Two-sided corrected confidence interval.
        CriticalT = -tinv(Alpha/2,DF);
    
        Margin = CriticalT*SE;
    
        CI = [MeanDifference-Margin, ...
              MeanDifference+Margin];
    end
    
    
    
    %% 5. Output structure
    
    Stats = struct();
    
    Stats.NumSplits = NumSplits;
    
    Stats.MeanA = MeanA;
    
    Stats.MeanB = MeanB;
    
    Stats.MeanDifference = MeanDifference;
    
    Stats.StdDifference = StdDifference;
    
    Stats.VarianceDifference = VarianceDifference;
    
    Stats.Correction = Correction;
    
    Stats.SE = SE;
    
    Stats.T = T;
    
    Stats.DF = DF;
    
    Stats.P = P;
    
    Stats.CI = CI;
    
    Stats.Alpha = Alpha;
    
    Stats.CorrectionInfo = CorrectionInfo;
end