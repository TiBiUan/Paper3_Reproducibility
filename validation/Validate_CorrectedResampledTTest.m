% Validate_CorrectedResampledTTest
%
% Validate GSPTB_CorrectedResampledTTest using
% analytical solutions, independent statistical
% computations, invariance properties, degenerate
% comparisons, and archived Paper 3 partitions.
%
% DEPENDENCIES
%
%   GSPTB_CorrectedResampledTTest
%   GSPTB_ComputeResamplingCorrection
%
%   Statistics and Machine Learning Toolbox
%
%   Inputs/Paper3_PredictionSplits.mat



%% 1. Initialization

clear;
clc;


ProjectRoot = fileparts(fileparts(mfilename('fullpath')));

Root = fullfile(ProjectRoot,'Inputs');


addpath(fullfile(ProjectRoot,'src','statistics'));


PreviousRNG = rng;

RNGCleanup = onCleanup(@() rng(PreviousRNG));

rng(42,'twister');


ValidationTimer = tic;


Tolerance = 1e-12;

CITolerance = 1e-9;


NumTests = 16;

Passed = false(NumTests,1);


MaxAnalyticalError = 0;

MaxIndependentError = 0;

MaxHistoricalError = 0;

MaxCorrectionError = 0;

MaxOrientationError = 0;

MaxOffsetError = 0;

MaxScalingError = 0;

MaxOrderingError = 0;

MaxPrecisionError = 0;

MaxCIError = 0;

MaxTailRelativeError = 0;


NumIndependentComparisons = 0;

NumHistoricalComparisons = 0;

NumOrientationComparisons = 0;

NumOffsetComparisons = 0;

NumScalingComparisons = 0;

NumOrderingComparisons = 0;

NumPrecisionComparisons = 0;

NumCIComparisons = 0;

NumDegenerateComparisons = 0;

NumExtremeComparisons = 0;

NumInvalidCases = 0;


fprintf('Corrected resampled t-test validation\n');

fprintf('=====================================\n\n');



%% 2. Test 1: Analytical paired comparison

% With two paired observations, the t-distribution
% has one degree of freedom and is equivalent to
% the standard Cauchy distribution.

A = [0;0];

B = [1;3];


NumTrain = [80;80];

NumTest = [20;20];


Alpha = 0.05;


Stats = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,Alpha);


ExpectedMean = 2;

ExpectedVariance = 2;

ExpectedCorrection = 0.75;

ExpectedSE = sqrt(1.5);

ExpectedT = 2/sqrt(1.5);

ExpectedDF = 1;


% Analytical Cauchy tail probability.

ExpectedP = 1-2*atan(abs(ExpectedT))/pi;


% Analytical Cauchy critical value.

CriticalT = cot(pi*Alpha/2);


ExpectedCI = ExpectedMean + ...
    [-1,1]*CriticalT*ExpectedSE;


Actual = [ ...
    Stats.MeanA, ...
    Stats.MeanB, ...
    Stats.MeanDifference, ...
    Stats.VarianceDifference, ...
    Stats.StdDifference, ...
    Stats.Correction, ...
    Stats.SE, ...
    Stats.T, ...
    Stats.DF, ...
    Stats.P];


Expected = [ ...
    0, ...
    2, ...
    ExpectedMean, ...
    ExpectedVariance, ...
    sqrt(ExpectedVariance), ...
    ExpectedCorrection, ...
    ExpectedSE, ...
    ExpectedT, ...
    ExpectedDF, ...
    ExpectedP];


Error = AssertClose(Actual,Expected,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


Error = AssertClose(Stats.CI,ExpectedCI,CITolerance);

MaxCIError = max(MaxCIError,Error);


assert(Stats.NumSplits == 2, ...
    'Unexpected number of paired observations.');

assert(Stats.Alpha == Alpha, ...
    'Unexpected confidence interval significance level.');


Passed(1) = true;

fprintf('Test 1 passed: analytical comparison.\n');



%% 3. Test 2: Independent statistical computation

NumSplitValues = [2,3,5,10,25,50,100,200];

NumRealizations = 20;


for M = NumSplitValues
    for r = 1:NumRealizations

        A = 0.1+0.05*randn(M,1);

        B = A+0.01+0.02*randn(M,1);


        NumTrain = randi([600,750],M,1);

        NumTest = 875-NumTrain;


        Stats = GSPTB_CorrectedResampledTTest( ...
            A,B,NumTrain,NumTest);


        Expected = IndependentStatistics( ...
            A,B,NumTrain,NumTest);


        ActualValues = [ ...
            Stats.MeanA, ...
            Stats.MeanB, ...
            Stats.MeanDifference, ...
            Stats.VarianceDifference, ...
            Stats.StdDifference, ...
            Stats.Correction, ...
            Stats.SE, ...
            Stats.T, ...
            Stats.DF, ...
            Stats.P];


        ExpectedValues = [ ...
            Expected.MeanA, ...
            Expected.MeanB, ...
            Expected.MeanDifference, ...
            Expected.VarianceDifference, ...
            Expected.StdDifference, ...
            Expected.Correction, ...
            Expected.SE, ...
            Expected.T, ...
            Expected.DF, ...
            Expected.P];


        Error = AssertClose( ...
            ActualValues,ExpectedValues,Tolerance);

        MaxIndependentError = ...
            max(MaxIndependentError,Error);


        NumIndependentComparisons = ...
            NumIndependentComparisons + ...
            numel(ExpectedValues);
    end
end


Passed(2) = true;

fprintf('Test 2 passed: independent computation.\n');

fprintf('  Independent scalar comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxIndependentError);



%% 4. Test 3: Conventional nominal correction

% Reproduce the conventional fixed-ratio corrected
% resampled t-test expressions.

NumSplitValues = [5,10,25,50,100];

NumRealizations = 20;


for M = NumSplitValues
    for r = 1:NumRealizations

        A = 0.1+0.05*randn(M,1);

        B = A+0.01+0.02*randn(M,1);


        NumTrain = repmat(700,M,1);

        NumTest = repmat(175,M,1);


        Stats = GSPTB_CorrectedResampledTTest( ...
            A,B,NumTrain,NumTest);


        Differences = B-A;


        HistoricalMean = mean(Differences);

        HistoricalVariance = var(Differences,0);

        HistoricalCorrection = 1/M+0.25;


        HistoricalSE = sqrt( ...
            HistoricalCorrection*HistoricalVariance);


        HistoricalT = HistoricalMean/HistoricalSE;


        HistoricalP = ...
            2*(1-tcdf(abs(HistoricalT),M-1));


        HistoricalMargin = ...
            tinv(0.975,M-1)*HistoricalSE;


        HistoricalCI = HistoricalMean + ...
            [-1,1]*HistoricalMargin;


        Actual = [ ...
            Stats.MeanDifference, ...
            Stats.VarianceDifference, ...
            Stats.Correction, ...
            Stats.SE, ...
            Stats.T, ...
            Stats.P];


        Expected = [ ...
            HistoricalMean, ...
            HistoricalVariance, ...
            HistoricalCorrection, ...
            HistoricalSE, ...
            HistoricalT, ...
            HistoricalP];


        Error = AssertClose( ...
            Actual,Expected,Tolerance);

        MaxHistoricalError = ...
            max(MaxHistoricalError,Error);


        Error = AssertClose( ...
            Stats.CI,HistoricalCI,CITolerance);

        MaxCIError = max(MaxCIError,Error);


        NumHistoricalComparisons = ...
            NumHistoricalComparisons + ...
            numel(Expected)+numel(HistoricalCI);
    end
end


Passed(3) = true;

fprintf('Test 3 passed: nominal correction.\n');

fprintf('  Scalar expression comparisons: %d\n', ...
    NumHistoricalComparisons);

fprintf('  Maximum non-CI error: %.12g\n', ...
    MaxHistoricalError);



%% 5. Test 4: Realized variable-size correction

NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


A = [0.10;0.12;0.11;0.13];

B = [0.13;0.14;0.12;0.15];


StatsRealized = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


StatsNominal = GSPTB_CorrectedResampledTTest( ...
    A,B,repmat(700,4,1),repmat(175,4,1));


ExpectedCorrection = 1/4 + ...
    (175/700+174/701+173/702+172/703)/4;


Error = AssertClose( ...
    StatsRealized.Correction, ...
    ExpectedCorrection,Tolerance);

MaxCorrectionError = max(MaxCorrectionError,Error);


% Descriptive statistics must remain unchanged.

AssertSameDescriptiveStatistics( ...
    StatsRealized,StatsNominal);


ExpectedSERatio = sqrt( ...
    StatsRealized.Correction/StatsNominal.Correction);


ExpectedTRatio = 1/ExpectedSERatio;


Error = AssertClose( ...
    StatsRealized.SE/StatsNominal.SE, ...
    ExpectedSERatio,Tolerance);

MaxCorrectionError = max(MaxCorrectionError,Error);


Error = AssertClose( ...
    StatsRealized.T/StatsNominal.T, ...
    ExpectedTRatio,Tolerance);

MaxCorrectionError = max(MaxCorrectionError,Error);


assert(StatsRealized.SE < StatsNominal.SE, ...
    'Unexpected standard error change.');

assert(abs(StatsRealized.T) > abs(StatsNominal.T), ...
    'Unexpected t-statistic change.');

assert(StatsRealized.P < StatsNominal.P, ...
    'Unexpected p-value change.');


Passed(4) = true;

fprintf('Test 4 passed: realized correction.\n');



%% 6. Test 5: Difference orientation

M = 100;


NumTrain = randi([700,703],M,1);

NumTest = 875-NumTrain;


NumRealizations = 50;


for r = 1:NumRealizations

    A = 0.1+0.05*randn(M,1);

    B = A+0.01+0.02*randn(M,1);


    Forward = GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest);

    Reverse = GSPTB_CorrectedResampledTTest( ...
        B,A,NumTrain,NumTest);


    Actual = [ ...
        Reverse.MeanA, ...
        Reverse.MeanB, ...
        Reverse.MeanDifference, ...
        Reverse.VarianceDifference, ...
        Reverse.StdDifference, ...
        Reverse.Correction, ...
        Reverse.SE, ...
        Reverse.T, ...
        Reverse.DF, ...
        Reverse.P, ...
        Reverse.CI];


    Expected = [ ...
        Forward.MeanB, ...
        Forward.MeanA, ...
        -Forward.MeanDifference, ...
        Forward.VarianceDifference, ...
        Forward.StdDifference, ...
        Forward.Correction, ...
        Forward.SE, ...
        -Forward.T, ...
        Forward.DF, ...
        Forward.P, ...
        -fliplr(Forward.CI)];


    Error = AssertClose(Actual,Expected,Tolerance);

    MaxOrientationError = ...
        max(MaxOrientationError,Error);


    NumOrientationComparisons = ...
        NumOrientationComparisons+numel(Expected);
end


Passed(5) = true;

fprintf('Test 5 passed: difference orientation.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumOrientationComparisons);



%% 7. Test 6: Common additive offsets

M = 100;


A = 0.1+0.05*randn(M,1);

B = A+0.01+0.02*randn(M,1);


NumTrain = randi([700,703],M,1);

NumTest = 875-NumTrain;


Reference = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


Offsets = [-10,-1,-0.1,0,0.1,1,10];


for Offset = Offsets

    Stats = GSPTB_CorrectedResampledTTest( ...
        A+Offset,B+Offset,NumTrain,NumTest);


    Actual = [ ...
        Stats.MeanA, ...
        Stats.MeanB, ...
        Stats.MeanDifference, ...
        Stats.VarianceDifference, ...
        Stats.StdDifference, ...
        Stats.Correction, ...
        Stats.SE, ...
        Stats.T, ...
        Stats.DF, ...
        Stats.P, ...
        Stats.CI];


    Expected = [ ...
        Reference.MeanA+Offset, ...
        Reference.MeanB+Offset, ...
        Reference.MeanDifference, ...
        Reference.VarianceDifference, ...
        Reference.StdDifference, ...
        Reference.Correction, ...
        Reference.SE, ...
        Reference.T, ...
        Reference.DF, ...
        Reference.P, ...
        Reference.CI];


    Error = AssertClose(Actual,Expected,Tolerance);

    MaxOffsetError = max(MaxOffsetError,Error);


    NumOffsetComparisons = ...
        NumOffsetComparisons+numel(Expected);
end


Passed(6) = true;

fprintf('Test 6 passed: common additive offsets.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumOffsetComparisons);



%% 8. Test 7: Positive performance scaling

M = 100;


A = 0.1+0.05*randn(M,1);

B = A+0.01+0.02*randn(M,1);


NumTrain = randi([700,703],M,1);

NumTest = 875-NumTrain;


Reference = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


ScaleFactors = [0.01,0.1,0.5,1,2,10,100];


for Scale = ScaleFactors

    Stats = GSPTB_CorrectedResampledTTest( ...
        Scale*A,Scale*B,NumTrain,NumTest);


    Actual = [ ...
        Stats.MeanA, ...
        Stats.MeanB, ...
        Stats.MeanDifference, ...
        Stats.VarianceDifference, ...
        Stats.StdDifference, ...
        Stats.Correction, ...
        Stats.SE, ...
        Stats.T, ...
        Stats.DF, ...
        Stats.P, ...
        Stats.CI];


    Expected = [ ...
        Scale*Reference.MeanA, ...
        Scale*Reference.MeanB, ...
        Scale*Reference.MeanDifference, ...
        Scale^2*Reference.VarianceDifference, ...
        Scale*Reference.StdDifference, ...
        Reference.Correction, ...
        Scale*Reference.SE, ...
        Reference.T, ...
        Reference.DF, ...
        Reference.P, ...
        Scale*Reference.CI];


    Error = AssertClose(Actual,Expected,Tolerance);

    MaxScalingError = max(MaxScalingError,Error);


    NumScalingComparisons = ...
        NumScalingComparisons+numel(Expected);
end


Passed(7) = true;

fprintf('Test 7 passed: positive scaling.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumScalingComparisons);



%% 9. Test 8: Resampling iteration ordering

M = 100;


A = 0.1+0.05*randn(M,1);

B = A+0.01+0.02*randn(M,1);


NumTrain = randi([700,703],M,1);

NumTest = 875-NumTrain;


Reference = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


NumPermutations = 100;


for r = 1:NumPermutations

    Order = randperm(M);


    Stats = GSPTB_CorrectedResampledTTest( ...
        A(Order),B(Order), ...
        NumTrain(Order),NumTest(Order));


    Actual = StatisticalVector(Stats);

    Expected = StatisticalVector(Reference);


    Error = AssertClose(Actual,Expected,Tolerance);

    MaxOrderingError = max(MaxOrderingError,Error);


    ExpectedRatios = ...
        NumTest(Order)./NumTrain(Order);


    assert(isequal( ...
        Stats.CorrectionInfo.TestTrainRatios, ...
        ExpectedRatios(:)), ...
        'Correction diagnostics lost partition ordering.');


    NumOrderingComparisons = ...
        NumOrderingComparisons+numel(Expected);
end


Passed(8) = true;

fprintf('Test 8 passed: resampling ordering.\n');

fprintf('  Permutations: %d\n',NumPermutations);

fprintf('  Scalar comparisons: %d\n', ...
    NumOrderingComparisons);



%% 10. Test 9: Vector orientation

A = [0.10;0.12;0.11;0.13];

B = [0.13;0.14;0.12;0.15];


NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


Reference = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


% Test all row/column combinations independently.

NumOrientationCases = 0;


for a = 0:1
    for b = 0:1
        for c = 0:1
            for d = 0:1

                AA = A;

                BB = B;

                Train = NumTrain;

                Test = NumTest;


                if a
                    AA = AA';
                end

                if b
                    BB = BB';
                end

                if c
                    Train = Train';
                end

                if d
                    Test = Test';
                end


                Stats = ...
                    GSPTB_CorrectedResampledTTest( ...
                        AA,BB,Train,Test);


                assert(isequaln(Stats,Reference), ...
                    'Results depend on vector orientation.');


                NumOrientationCases = ...
                    NumOrientationCases+1;
            end
        end
    end
end


Passed(9) = true;

fprintf('Test 9 passed: vector orientation.\n');

fprintf('  Exact orientation combinations: %d\n', ...
    NumOrientationCases);



%% 11. Test 10: Numerical precision

M = 100;


A = 0.1+0.05*randn(M,1);

B = A+0.01+0.02*randn(M,1);


NumTrain = randi([700,703],M,1);

NumTest = 875-NumTrain;


PerformanceTypes = {'single','double'};


for i = 1:numel(PerformanceTypes)
    for j = 1:numel(PerformanceTypes)

        AA = cast(A,PerformanceTypes{i});

        BB = cast(B,PerformanceTypes{j});


        Stats = GSPTB_CorrectedResampledTTest( ...
            AA,BB,NumTrain,NumTest);


        Expected = GSPTB_CorrectedResampledTTest( ...
            double(AA),double(BB),NumTrain,NumTest);


        assert(isequaln(Stats,Expected), ...
            'Input precision conversion differs.');


        Fields = fieldnames(Stats);


        for f = 1:numel(Fields)

            Field = Fields{f};


            if isnumeric(Stats.(Field))

                assert(isa(Stats.(Field),'double'), ...
                    'Unexpected output precision: %s.', ...
                    Field);
            end
        end


        NumPrecisionComparisons = ...
            NumPrecisionComparisons+1;
    end
end


% Quantify the effect of converting performance
% measurements to single precision before testing.

StatsDouble = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


StatsSingle = GSPTB_CorrectedResampledTTest( ...
    single(A),single(B),NumTrain,NumTest);


MaxPrecisionError = max(abs( ...
    StatisticalVector(StatsSingle)- ...
    StatisticalVector(StatsDouble)));


assert(MaxPrecisionError <= 1e-5, ...
    'Unexpected single-double discrepancy.');


Passed(10) = true;

fprintf('Test 10 passed: numerical precision.\n');

fprintf('  Exact precision combinations: %d\n', ...
    NumPrecisionComparisons);

fprintf('  Maximum single-double discrepancy: %.12g\n', ...
    MaxPrecisionError);



%% 12. Test 11: Identically zero differences

NumSplitValues = [2,5,10,25,50,100];


for M = NumSplitValues

    A = randn(M,1);

    B = A;


    NumTrain = repmat(700,M,1);

    NumTest = repmat(175,M,1);


    Stats = GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest);


    assert(Stats.MeanA == Stats.MeanB, ...
        'Identical performance means differ.');

    assert(Stats.MeanDifference == 0, ...
        'Identical performance produced a difference.');

    assert(Stats.VarianceDifference == 0, ...
        'Identical performance produced nonzero variance.');

    assert(Stats.StdDifference == 0, ...
        'Identical performance produced nonzero SD.');

    assert(Stats.SE == 0, ...
        'Identical performance produced nonzero SE.');

    assert(Stats.T == 0, ...
        'Identical performance must produce T = 0.');

    assert(Stats.P == 1, ...
        'Identical performance must produce P = 1.');

    assert(isequal(Stats.CI,[0,0]), ...
        'Unexpected zero-difference confidence interval.');

    assert(Stats.DF == M-1, ...
        'Unexpected degrees of freedom.');


    NumDegenerateComparisons = ...
        NumDegenerateComparisons+1;
end


Passed(11) = true;

fprintf('Test 11 passed: identically zero differences.\n');



%% 13. Test 12: Constant nonzero differences

NumSplitValues = [2,5,10,25,50,100];


ConstantDifferences = [-1,-0.1,-0.01,0.01,0.1,1];


for M = NumSplitValues
    for Delta = ConstantDifferences

        % Use zero-valued reference measurements to
        % ensure exactly constant floating-point
        % differences.

        A = zeros(M,1);

        B = repmat(Delta,M,1);


        NumTrain = repmat(700,M,1);

        NumTest = repmat(175,M,1);


        Stats = GSPTB_CorrectedResampledTTest( ...
            A,B,NumTrain,NumTest);


        assert(Stats.MeanDifference == Delta, ...
            'Constant difference was not preserved.');

        assert(Stats.VarianceDifference == 0, ...
            'Constant difference produced nonzero variance.');

        assert(Stats.StdDifference == 0, ...
            'Constant difference produced nonzero SD.');

        assert(Stats.SE == 0, ...
            'Constant difference produced nonzero SE.');

        assert(isequal(Stats.T,sign(Delta)*Inf), ...
            'Incorrect signed infinite t-statistic.');

        assert(Stats.P == 0, ...
            'Constant nonzero difference must give P = 0.');

        assert(isequal(Stats.CI,[Delta,Delta]), ...
            'Incorrect constant-difference interval.');


        NumDegenerateComparisons = ...
            NumDegenerateComparisons+1;
    end
end


Passed(12) = true;

fprintf('Test 12 passed: constant nonzero differences.\n');

fprintf('  Total degenerate comparisons: %d\n', ...
    NumDegenerateComparisons);



%% 14. Test 13: Confidence interval consistency

NumSplitValues = [2,5,10,25,50,100];

AlphaValues = [0.01,0.025,0.05,0.10,0.20];


NumRealizations = 20;


MaxCITailError = 0;

NumDecisionComparisons = 0;


for M = NumSplitValues
    for Alpha = AlphaValues
        for r = 1:NumRealizations

            A = 0.1+0.05*randn(M,1);


            % Generate both significant and
            % nonsignificant paired comparisons.

            Offset = 0.1*(2*rand-1);

            B = A+Offset+0.02*randn(M,1);


            NumTrain = randi([700,703],M,1);

            NumTest = 875-NumTrain;


            Stats = ...
                GSPTB_CorrectedResampledTTest( ...
                    A,B,NumTrain,NumTest,Alpha);


            assert(Stats.CI(1) <= ...
                Stats.MeanDifference && ...
                Stats.CI(2) >= ...
                Stats.MeanDifference, ...
                'CI does not contain the estimated mean.');


            % Verify the midpoint of the interval.

            Error = AssertClose( ...
                mean(Stats.CI), ...
                Stats.MeanDifference,Tolerance);

            MaxCIError = max(MaxCIError,Error);


            % Independently evaluate the probability
            % associated with each confidence limit
            % using the incomplete beta function.

            LowerT = abs( ...
                (Stats.CI(1)-Stats.MeanDifference)/ ...
                Stats.SE);

            UpperT = abs( ...
                (Stats.CI(2)-Stats.MeanDifference)/ ...
                Stats.SE);


            LowerP = IndependentTwoSidedP( ...
                LowerT,Stats.DF);

            UpperP = IndependentTwoSidedP( ...
                UpperT,Stats.DF);


            Error = AssertClose( ...
                [LowerP,UpperP], ...
                [Alpha,Alpha],CITolerance);

            MaxCITailError = ...
                max(MaxCITailError,Error);


            NumCIComparisons = ...
                NumCIComparisons+3;


            % For a nondegenerate two-sided test,
            % exclusion of zero should correspond
            % to significance at the same alpha.

            SignificantP = Stats.P < Alpha;

            SignificantCI = ...
                Stats.CI(1) > 0 || Stats.CI(2) < 0;


            % Avoid ambiguous decisions at the exact
            % numerical significance boundary.

            if abs(Stats.P-Alpha) > CITolerance

                assert(SignificantP == SignificantCI, ...
                    'P-value and CI decisions differ.');


                NumDecisionComparisons = ...
                    NumDecisionComparisons+1;
            end
        end
    end
end


% Verify the default significance level.

A = [0.10;0.12;0.11;0.13];

B = [0.13;0.14;0.12;0.15];


NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


StatsDefault = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


StatsExplicit = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,0.05);


StatsEmpty = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,[]);


assert(isequaln( ...
    StatsDefault,StatsExplicit,StatsEmpty), ...
    'Default significance level differs.');


% Verify interval nesting as confidence increases.

Stats90 = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,0.10);

Stats95 = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,0.05);

Stats99 = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest,0.01);


assert(Stats99.CI(1) < Stats95.CI(1) && ...
       Stats95.CI(1) < Stats90.CI(1), ...
       'Lower confidence limits are not nested.');

assert(Stats99.CI(2) > Stats95.CI(2) && ...
       Stats95.CI(2) > Stats90.CI(2), ...
       'Upper confidence limits are not nested.');


assert(isequal(Stats90.P,Stats95.P,Stats99.P), ...
    'Unadjusted p-value depends on Alpha.');


Passed(13) = true;

fprintf('Test 13 passed: confidence intervals.\n');

fprintf('  CI scalar comparisons: %d\n', ...
    NumCIComparisons);

fprintf('  Significance decision comparisons: %d\n', ...
    NumDecisionComparisons);

fprintf('  Maximum CI tail probability error: %.12g\n', ...
    MaxCITailError);



%% 15. Test 14: Extreme t-statistics

% Verify that very small p-values are retained when
% subtraction from one would lose numerical precision.

M = 100;


NumTrain = repmat(700,M,1);

NumTest = repmat(175,M,1);


A = zeros(M,1);


Noise = linspace(-1,1,M)';

Noise = Noise-mean(Noise);

Noise = Noise/std(Noise,0);


NoiseScales = [0.1,0.01,0.001,0.0001];


NumCancellationCases = 0;

NumUnderflowCases = 0;


for Scale = NoiseScales

    B = 1+Scale*Noise;


    Stats = GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest);


    assert(isfinite(Stats.T), ...
        'Unexpected infinite nondegenerate t-statistic.');

    ExpectedP = IndependentTwoSidedP( ...
    Stats.T,Stats.DF);


    if ExpectedP > 0
    
        % Representable extreme-tail probability.
    
        assert(Stats.P > 0 && Stats.P < 1, ...
            'Extreme p-value was not retained.');
    
    
        RelativeError = ...
            abs(Stats.P-ExpectedP)/ExpectedP;
    
    
        assert(RelativeError <= 1e-9, ...
            'Extreme-tail relative error exceeds tolerance.');
    
    
        MaxTailRelativeError = max( ...
            MaxTailRelativeError,RelativeError);
    
    else
    
        % Expected numerical underflow.
        %
        % Independently establish that the theoretical
        % probability is below the representable range
        % using an upper bound on the incomplete beta
        % function evaluated in logarithmic space.
    
        X = Stats.DF/(Stats.DF+Stats.T^2);
    
        BetaA = Stats.DF/2;
    
        BetaB = 0.5;
    
    
        LogUpperBound = ...
            BetaA*log(X) ...
            -log(BetaA) ...
            -betaln(BetaA,BetaB) ...
            -0.5*log1p(-X);
    
    
        LogSmallestPositive = log(eps(0));
    
    
        assert(LogUpperBound < ...
            LogSmallestPositive-log(2), ...
            'Zero reference probability is not explained by underflow.');
    
        assert(Stats.P == 0, ...
            'Unexpected probability in the underflow regime.');
    
    
        NumUnderflowCases = NumUnderflowCases+1;
    end


    HistoricalP = ...
        2*(1-tcdf(abs(Stats.T),Stats.DF));


    if HistoricalP == 0 && Stats.P > 0

        NumCancellationCases = ...
            NumCancellationCases+1;
    end


    Reverse = GSPTB_CorrectedResampledTTest( ...
        B,A,NumTrain,NumTest);


    assert(Reverse.T == -Stats.T, ...
        'Extreme t-statistic sign reversal differs.');

    assert(Reverse.P == Stats.P, ...
        'Extreme p-value depends on difference sign.');


    NumExtremeComparisons = ...
        NumExtremeComparisons+2;


    fprintf('  T = %.12g, P = %.12g\n', ...
        Stats.T,Stats.P);
end


assert(NumCancellationCases > 0, ...
    'Expected cancellation cases were not encountered.');

assert(NumUnderflowCases == 1, ...
    'Unexpected number of numerical underflow cases.');


Passed(14) = true;

fprintf('Test 14 passed: extreme t-statistics.\n');

fprintf('  Extreme-tail comparisons: %d\n', ...
    NumExtremeComparisons);

fprintf('  Cancellation cases avoided: %d\n', ...
    NumCancellationCases);

fprintf('  Expected numerical underflow cases: %d\n', ...
    NumUnderflowCases);

fprintf('  Maximum relative tail error: %.12g\n', ...
    MaxTailRelativeError);



%% 16. Test 15: Archived Paper 3 partitions


%% 16.1. Load archived partitions

PartitionFile = fullfile( ...
    Root,'Paper3_PredictionSplits.mat');


assert(isfile(PartitionFile), ...
    'Prediction partition archive not found.');


Loaded = load(PartitionFile,'PredSplits');


assert(isfield(Loaded,'PredSplits'), ...
    'Archive does not contain PredSplits.');


PredSplits = Loaded.PredSplits;


assert(iscell(PredSplits.tt) && ...
       iscell(PredSplits.leftout), ...
       'Unexpected archived partition format.');


NumOuter = numel(PredSplits.tt);


assert(NumOuter == 100, ...
    'Unexpected archived outer split count.');

assert(numel(PredSplits.leftout) == NumOuter, ...
    'Training and test split counts differ.');


NumSubjects = 875;


NumTrain = zeros(NumOuter,1);

NumTest = zeros(NumOuter,1);


for no = 1:NumOuter

    Train = PartitionIndices( ...
        PredSplits.tt{no},NumSubjects);

    Test = PartitionIndices( ...
        PredSplits.leftout{no},NumSubjects);


    assert(isempty(intersect(Train,Test)), ...
        'Overlapping outer partition.');

    assert(isequal(sort([Train;Test]), ...
        (1:NumSubjects)'), ...
        'Incomplete outer partition.');


    NumTrain(no) = numel(Train);

    NumTest(no) = numel(Test);
end


%% 16.2. Full-cohort corrected comparison

% Synthetic performance measurements paired with
% the actual archived resampling partitions.

A = 0.1+0.05*randn(NumOuter,1);

B = A+0.01+0.02*randn(NumOuter,1);


StatsRealized = GSPTB_CorrectedResampledTTest( ...
    A,B,NumTrain,NumTest);


StatsNominal = GSPTB_CorrectedResampledTTest( ...
    A,B,repmat(700,NumOuter,1), ...
    repmat(175,NumOuter,1));


ExpectedCorrection = 1/100 + ...
    (52*(175/700)+35*(174/701)+ ...
     9*(173/702)+4*(172/703))/100;


Error = AssertClose( ...
    StatsRealized.Correction, ...
    ExpectedCorrection,Tolerance);

MaxCorrectionError = max(MaxCorrectionError,Error);


AssertSameDescriptiveStatistics( ...
    StatsRealized,StatsNominal);


Expected = IndependentStatistics( ...
    A,B,NumTrain,NumTest);


Error = AssertClose( ...
    [StatsRealized.SE, ...
     StatsRealized.T, ...
     StatsRealized.P], ...
    [Expected.SE, ...
     Expected.T, ...
     Expected.P],Tolerance);

MaxIndependentError = ...
    max(MaxIndependentError,Error);


NumIndependentComparisons = ...
    NumIndependentComparisons+3;


RelativeSEChange = 100*( ...
    StatsRealized.SE/StatsNominal.SE-1);


ExpectedSEChange = 100*(sqrt( ...
    ExpectedCorrection/0.26)-1);


Error = AssertClose( ...
    RelativeSEChange,ExpectedSEChange,Tolerance);

MaxCorrectionError = max(MaxCorrectionError,Error);


%% 16.3. Explicit subset of outer splits

% Verify that the correction is recomputed using
% only the paired observations supplied to the test.

Selected = sort(randperm(NumOuter,60));


StatsSubset = GSPTB_CorrectedResampledTTest( ...
    A(Selected),B(Selected), ...
    NumTrain(Selected),NumTest(Selected));


ExpectedSubset = IndependentStatistics( ...
    A(Selected),B(Selected), ...
    NumTrain(Selected),NumTest(Selected));


assert(StatsSubset.NumSplits == 60, ...
    'Incorrect subset observation count.');

assert(StatsSubset.DF == 59, ...
    'Incorrect subset degrees of freedom.');


Error = AssertClose( ...
    [StatsSubset.Correction, ...
     StatsSubset.SE, ...
     StatsSubset.T, ...
     StatsSubset.P], ...
    [ExpectedSubset.Correction, ...
     ExpectedSubset.SE, ...
     ExpectedSubset.T, ...
     ExpectedSubset.P],Tolerance);

MaxIndependentError = ...
    max(MaxIndependentError,Error);


NumIndependentComparisons = ...
    NumIndependentComparisons+4;


assert(StatsSubset.Correction ~= ...
       StatsRealized.Correction, ...
       'Subset correction was not recomputed.');


%% 16.4. Report empirical partition results

fprintf('  Archived participants: %d\n',NumSubjects);

fprintf('  Archived outer splits: %d\n',NumOuter);


fprintf('  Full-cohort nominal correction: %.12g\n', ...
    StatsNominal.Correction);

fprintf('  Full-cohort realized correction: %.12g\n', ...
    StatsRealized.Correction);


fprintf('  Relative SE change: %.8f%%\n', ...
    RelativeSEChange);


fprintf('  Nominal t-statistic: %.12g\n', ...
    StatsNominal.T);

fprintf('  Realized t-statistic: %.12g\n', ...
    StatsRealized.T);


fprintf('  Nominal p-value: %.12g\n', ...
    StatsNominal.P);

fprintf('  Realized p-value: %.12g\n', ...
    StatsRealized.P);


fprintf('  Subset outer splits: %d\n', ...
    StatsSubset.NumSplits);

fprintf('  Subset degrees of freedom: %d\n', ...
    StatsSubset.DF);

fprintf('  Subset correction: %.12g\n', ...
    StatsSubset.Correction);


Passed(15) = true;

fprintf('Test 15 passed: archived partitions.\n');



%% 17. Test 16: Invalid input rejection

A = [0.10;0.12;0.11;0.13];

B = [0.13;0.14;0.12;0.15];


NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


InvalidCases = {

    'Missing partition sizes', ...
    @() GSPTB_CorrectedResampledTTest(A,B);

    'Too many inputs', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,0.05,1);

    'Empty reference measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        [],B,NumTrain,NumTest);

    'Empty alternative measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,[],NumTrain,NumTest);

    'Single paired observation', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A(1),B(1),NumTrain(1),NumTest(1));

    'Unequal performance vector lengths', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B(1:3),NumTrain,NumTest);

    'Nonvector reference measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        reshape(A,2,2),B,NumTrain,NumTest);

    'Nonvector alternative measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,reshape(B,2,2),NumTrain,NumTest);

    'Complex reference measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A+1i,B,NumTrain,NumTest);

    'Complex alternative measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B+1i,NumTrain,NumTest);

    'Integer reference measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        int32(A),B,NumTrain,NumTest);

    'Logical alternative measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B>0,NumTrain,NumTest);

    'Nonnumeric reference measurements', ...
    @() GSPTB_CorrectedResampledTTest( ...
        'abcd',B,NumTrain,NumTest);

    'NaN reference measurement', ...
    @() GSPTB_CorrectedResampledTTest( ...
        [NaN;A(2:end)],B,NumTrain,NumTest);

    'NaN alternative measurement', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,[NaN;B(2:end)],NumTrain,NumTest);

    'Infinite reference measurement', ...
    @() GSPTB_CorrectedResampledTTest( ...
        [Inf;A(2:end)],B,NumTrain,NumTest);

    'Infinite alternative measurement', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,[-Inf;B(2:end)],NumTrain,NumTest);

    'Incorrect training size count', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain(1:3),NumTest);

    'Incorrect test size count', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest(1:3));

    'Nonvector training sizes', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,reshape(NumTrain,2,2),NumTest);

    'Nonvector test sizes', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,reshape(NumTest,2,2));

    'Zero training size', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,[0;NumTrain(2:end)],NumTest);

    'Negative test size', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,[-1;NumTest(2:end)]);

    'Noninteger training size', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,[700.5;NumTrain(2:end)],NumTest);

    'Nonfinite test size', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,[NaN;NumTest(2:end)]);

    'Zero alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,0);

    'Negative alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,-0.05);

    'Unit alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,1);

    'Alpha above one', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,1.1);

    'NaN alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,NaN);

    'Infinite alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,Inf);

    'Nonscalar alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,[0.05,0.10]);

    'Complex alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,0.05+1i);

    'Nonnumeric alpha', ...
    @() GSPTB_CorrectedResampledTTest( ...
        A,B,NumTrain,NumTest,'a');

    'Overflowing paired differences', ...
    @() GSPTB_CorrectedResampledTTest( ...
        [-realmax;0],[realmax;0],[80;80],[20;20]);

    'Overflowing difference variance', ...
    @() GSPTB_CorrectedResampledTTest( ...
        [0;0],[-1e200;1e200],[80;80],[20;20]);

    'Underflowing nonconstant variance', ...
    @() GSPTB_CorrectedResampledTTest( ...
        [0;0],[-1e-200;1e-200],[80;80],[20;20])

    };


for i = 1:size(InvalidCases,1)

    AssertRejected(InvalidCases{i,2}, ...
        InvalidCases{i,1});


    NumInvalidCases = NumInvalidCases+1;
end


Passed(16) = true;

fprintf('Test 16 passed: invalid input rejection.\n');

fprintf('  Rejected invalid cases: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));



%% 18. Global validation summary

TotalRuntime = toc(ValidationTimer);


fprintf('\n');

fprintf('Global validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);


fprintf('Independent scalar comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('Nominal-expression comparisons: %d\n', ...
    NumHistoricalComparisons);

fprintf('Sign reversal scalar comparisons: %d\n', ...
    NumOrientationComparisons);

fprintf('Offset scalar comparisons: %d\n', ...
    NumOffsetComparisons);

fprintf('Scaling scalar comparisons: %d\n', ...
    NumScalingComparisons);

fprintf('Ordering scalar comparisons: %d\n', ...
    NumOrderingComparisons);

fprintf('Vector orientation combinations: %d\n', ...
    NumOrientationCases);

fprintf('Precision combinations: %d\n', ...
    NumPrecisionComparisons);

fprintf('Degenerate comparisons: %d\n', ...
    NumDegenerateComparisons);

fprintf('Confidence interval comparisons: %d\n', ...
    NumCIComparisons);

fprintf('Significance decision comparisons: %d\n', ...
    NumDecisionComparisons);

fprintf('Extreme-tail comparisons: %d\n', ...
    NumExtremeComparisons);

fprintf('Cancellation cases avoided: %d\n', ...
    NumCancellationCases);

fprintf('Archived outer partitions checked: %d\n', ...
    NumOuter);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));


fprintf('\n');


fprintf('Maximum analytical error: %.12g\n', ...
    MaxAnalyticalError);

fprintf('Maximum independent error: %.12g\n', ...
    MaxIndependentError);

fprintf('Maximum nominal-expression error: %.12g\n', ...
    MaxHistoricalError);

fprintf('Maximum correction error: %.12g\n', ...
    MaxCorrectionError);

fprintf('Maximum sign reversal error: %.12g\n', ...
    MaxOrientationError);

fprintf('Maximum offset error: %.12g\n', ...
    MaxOffsetError);

fprintf('Maximum scaling error: %.12g\n', ...
    MaxScalingError);

fprintf('Maximum ordering error: %.12g\n', ...
    MaxOrderingError);

fprintf('Maximum single-double discrepancy: %.12g\n', ...
    MaxPrecisionError);

fprintf('Maximum confidence interval error: %.12g\n', ...
    MaxCIError);

fprintf('Maximum CI tail probability error: %.12g\n', ...
    MaxCITailError);

fprintf('Maximum relative extreme-tail error: %.12g\n', ...
    MaxTailRelativeError);


fprintf('\n');


fprintf('Full-cohort nominal correction: %.12g\n', ...
    StatsNominal.Correction);

fprintf('Full-cohort realized correction: %.12g\n', ...
    StatsRealized.Correction);

fprintf('Full-cohort relative SE change: %.8f%%\n', ...
    RelativeSEChange);

fprintf('Subset correction: %.12g\n', ...
    StatsSubset.Correction);


fprintf('\n');


fprintf('Total validation time: %.4f seconds\n', ...
    TotalRuntime);


assert(all(Passed), ...
    'One or more validation tests failed.');


fprintf('\n');

fprintf('All corrected resampled t-test tests passed.\n');


clear RNGCleanup;



%% Local functions

function Stats = IndependentStatistics( ...
    A,B,NumTrain,NumTest)
% Independently compute corrected resampled t-test
% quantities using explicit scalar accumulation.

    A = double(A(:));

    B = double(B(:));

    NumTrain = double(NumTrain(:));

    NumTest = double(NumTest(:));


    M = numel(A);


    SumA = 0;

    SumB = 0;

    SumDifference = 0;

    SumRatio = 0;


    for m = 1:M

        SumA = SumA+A(m);

        SumB = SumB+B(m);

        SumDifference = ...
            SumDifference+(B(m)-A(m));

        SumRatio = ...
            SumRatio+NumTest(m)/NumTrain(m);
    end


    MeanA = SumA/M;

    MeanB = SumB/M;

    MeanDifference = SumDifference/M;


    SumSquaredDifference = 0;


    for m = 1:M

        Centered = ...
            (B(m)-A(m))-MeanDifference;


        SumSquaredDifference = ...
            SumSquaredDifference+Centered^2;
    end


    VarianceDifference = ...
        SumSquaredDifference/(M-1);


    StdDifference = sqrt(VarianceDifference);


    Correction = (1+SumRatio)/M;


    SE = sqrt(Correction*VarianceDifference);


    DF = M-1;


    T = MeanDifference/SE;


    P = IndependentTwoSidedP(T,DF);


    Stats = struct();


    Stats.MeanA = MeanA;

    Stats.MeanB = MeanB;

    Stats.MeanDifference = MeanDifference;

    Stats.VarianceDifference = VarianceDifference;

    Stats.StdDifference = StdDifference;

    Stats.Correction = Correction;

    Stats.SE = SE;

    Stats.T = T;

    Stats.DF = DF;

    Stats.P = P;
end



function P = IndependentTwoSidedP(T,DF)
% Evaluate a two-sided Student's t-distribution
% probability using the regularized incomplete
% beta function rather than tcdf.

    X = DF/(DF+T^2);


    P = betainc(X,DF/2,0.5);
end



function Values = StatisticalVector(Stats)
% Extract numerical statistical quantities for
% comparison, excluding partition-order diagnostics.

    Values = [ ...
        Stats.NumSplits, ...
        Stats.MeanA, ...
        Stats.MeanB, ...
        Stats.MeanDifference, ...
        Stats.StdDifference, ...
        Stats.VarianceDifference, ...
        Stats.Correction, ...
        Stats.SE, ...
        Stats.T, ...
        Stats.DF, ...
        Stats.P, ...
        Stats.CI, ...
        Stats.Alpha];
end



function AssertSameDescriptiveStatistics(A,B)
% Verify that changing the resampling correction
% does not affect descriptive statistical quantities.

    Fields = { ...
        'NumSplits', ...
        'MeanA', ...
        'MeanB', ...
        'MeanDifference', ...
        'StdDifference', ...
        'VarianceDifference', ...
        'DF', ...
        'Alpha'};


    for i = 1:numel(Fields)

        Field = Fields{i};


        assert(isequal(A.(Field),B.(Field)), ...
            'Descriptive statistic changed: %s.',Field);
    end
end



function Indices = PartitionIndices(Selection,NumSubjects)
% Convert a logical mask or numeric index vector
% into a validated column vector of indices.

    assert(isvector(Selection) && ~isempty(Selection), ...
        'Partition selection must be a nonempty vector.');


    if islogical(Selection)

        assert(numel(Selection) == NumSubjects, ...
            'Unexpected logical partition mask length.');


        Indices = find(Selection(:));

    else

        validateattributes(Selection,{'numeric'}, ...
            {'real','finite','integer','positive', ...
             '<=',NumSubjects});


        Indices = double(Selection(:));
    end


    assert(~isempty(Indices), ...
        'Partition contains no participants.');

    assert(numel(unique(Indices)) == numel(Indices), ...
        'Partition contains duplicate participants.');
end



function Error = AssertClose(Actual,Expected,Tolerance)
% Verify matching dimensions and finite numerical
% agreement within an absolute tolerance.

    assert(isequal(size(Actual),size(Expected)), ...
        'Comparison dimensions differ.');


    assert(all(isfinite(Actual(:))), ...
        'Actual values contain nonfinite entries.');

    assert(all(isfinite(Expected(:))), ...
        'Expected values contain nonfinite entries.');


    Error = max(abs( ...
        double(Actual(:))-double(Expected(:))));


    assert(Error <= Tolerance, ...
        'Maximum error %.12g exceeds tolerance %.12g.', ...
        Error,Tolerance);
end



function AssertRejected(FunctionHandle,Description)
% Verify that an invalid function call raises an error.

    Rejected = false;


    try

        FunctionHandle();

    catch ME

        Rejected = true;


        fprintf('  Rejected: %s\n',Description);

        fprintf('    %s\n',ME.message);
    end


    assert(Rejected, ...
        'Invalid input was not rejected: %s.', ...
        Description);
end