function [Correction,Info] = ...
    GSPTB_ComputeResamplingCorrection(NumTrain,NumTest)
% GSPTB_ComputeResamplingCorrection
%
% Compute the variance correction factor used in the
% corrected resampled t-test from realized training
% and test sample sizes.
%
% SYNTAX
%
%   Correction = GSPTB_ComputeResamplingCorrection( ...
%       NumTrain,NumTest)
%
%   [Correction,Info] = ...
%       GSPTB_ComputeResamplingCorrection( ...
%           NumTrain,NumTest)
%
% DESCRIPTION
%
%   Computes the variance multiplier:
%
%       Correction = 1/M + mean(NumTest./NumTrain),
%
%   where M is the number of resampling iterations.
%
%   For constant training and test sample sizes,
%   this reduces to the conventional corrected
%   resampled t-test variance multiplier:
%
%       Correction = 1/M + NTest/NTrain.
%
%   For varying sample sizes, the mean realized
%   test-to-training ratio is used.
%
% INPUTS
%
%   NumTrain
%       Real, finite, positive integer vector containing
%       the number of training observations in each
%       resampling iteration.
%
%   NumTest
%       Real, finite, positive integer vector containing
%       the number of test observations in each
%       resampling iteration.
%
%       NumTrain and NumTest must contain the same
%       number of elements, with at least two
%       resampling iterations.
%
% OUTPUTS
%
%   Correction
%       Scalar double-precision variance multiplier.
%
%       The corrected standard error is obtained as:
%
%           SE = sqrt(Correction*Variance),
%
%       where Variance is the sample variance of the
%       paired differences across resampling iterations.
%
%   Info
%       Structure containing the following diagnostics:
%
%       NumSplits
%           Number of resampling iterations.
%
%       NumTrain
%           Training sample sizes, as a column vector.
%
%       NumTest
%           Test sample sizes, as a column vector.
%
%       TestTrainRatios
%           Realized test-to-training ratios.
%
%       MeanTestTrainRatio
%           Mean realized test-to-training ratio.
%
%       MinTestTrainRatio
%           Minimum realized test-to-training ratio.
%
%       MaxTestTrainRatio
%           Maximum realized test-to-training ratio.
%
%       IndependentCorrection
%           Variance multiplier assuming independent
%           observations across resampling iterations.
%
%       Correction
%           Corrected variance multiplier.
%
%       SEMultiplier
%           Square root of the corrected variance
%           multiplier.
%
%       SEInflationFactor
%           Ratio between corrected and uncorrected
%           standard errors.
%
% NOTES
%
%   - Training and test sample sizes may vary across
%     resampling iterations.
%
%   - Row and column vectors are both supported.
%
%   - Sample sizes are converted to double precision
%     before computing the correction.
%
%   - The function does not require the total sample
%     size to remain constant across iterations.
%
%   - The function does not verify the independence,
%     disjointness, or family structure of partitions.
%     These properties must be verified separately.
%
%   - The correction accounts approximately for
%     dependence between resampling iterations.
%
%   - Using the mean realized test-to-training ratio
%     generalizes the conventional constant-ratio
%     correction to varying partition sizes.
%
%   - Missing resampling iterations must be handled
%     by the calling statistical routine. Only the
%     iterations included in a statistical comparison
%     should contribute to the correction.
%
% DEPENDENCIES
%
%   Base MATLAB.
%
% SEE ALSO
%
%   GSPTB_CorrectedResampledTTest.



    %% 1. Input validation
    
    narginchk(2,2);
    
    validateattributes(NumTrain,{'numeric'}, ...
        {'real','vector','finite','integer', ...
         'positive','nonempty'}, ...
        mfilename,'NumTrain',1);
    
    validateattributes(NumTest,{'numeric'}, ...
        {'real','vector','finite','integer', ...
         'positive','nonempty'}, ...
        mfilename,'NumTest',2);
    
    assert(numel(NumTrain) == numel(NumTest), ...
        'Training and test sample counts must have equal lengths.');
    
    assert(numel(NumTrain) >= 2, ...
        'At least two resampling iterations are required.');
    
    
    
    %% 2. Sample size initialization
    
    NumTrain = double(NumTrain(:));
    
    NumTest = double(NumTest(:));
    
    NumSplits = numel(NumTrain);
    
    
    
    %% 3. Resampling correction
    
    TestTrainRatios = NumTest./NumTrain;
    
    MeanTestTrainRatio = mean(TestTrainRatios);
    
    IndependentCorrection = 1/NumSplits;
    
    Correction = IndependentCorrection + MeanTestTrainRatio;
    
    assert(isfinite(Correction) && Correction > 0, ...
        'Resampling correction must be finite and positive.');
    
    
    
    %% 4. Diagnostic information
    
    if nargout > 1
    
        Info = struct();
    
        Info.NumSplits = NumSplits;
    
        Info.NumTrain = NumTrain;
    
        Info.NumTest = NumTest;
    
        Info.TestTrainRatios = TestTrainRatios;
    
        Info.MeanTestTrainRatio = MeanTestTrainRatio;
    
        Info.MinTestTrainRatio = min(TestTrainRatios);
    
        Info.MaxTestTrainRatio = max(TestTrainRatios);
    
        Info.IndependentCorrection = IndependentCorrection;
    
        Info.Correction = Correction;
    
        Info.SEMultiplier = sqrt(Correction);
    
        Info.SEInflationFactor = ...
            sqrt(Correction/IndependentCorrection);
    end
end