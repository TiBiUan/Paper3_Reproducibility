% Validate_CompareCurves
%
% Validate GSPTB_CompareCurves using analytical
% solutions, independent numerical computations,
% delegated statistical functions, invariance
% properties, Paper 3 integration grids, and
% archived prediction partitions.
%
% DEPENDENCIES
%
%   GSPTB_CompareCurves
%   GSPTB_ComputeNormalizedAUC
%   GSPTB_CorrectedResampledTTest
%   GSPTB_ComputeResamplingCorrection
%
%   Statistics and Machine Learning Toolbox.
%
% REQUIRED DATA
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

StatTolerance = 1e-9;

PrecisionTolerance = 1e-5;


NumTests = 14;

Passed = false(NumTests,1);


MaxConstantError = 0;

MaxLinearError = 0;

MaxNonuniformError = 0;

MaxIndependentAUCError = 0;

MaxIndependentStatError = 0;

MaxSignError = 0;

MaxOffsetError = 0;

MaxCoordinateError = 0;

MaxPrecisionError = 0;

MaxHistoricalAUCError = 0;

MaxNominalStatError = 0;

MaxRestrictedError = 0;

MaxArchivedError = 0;


NumConstantComparisons = 0;

NumLinearComparisons = 0;

NumNonuniformComparisons = 0;

NumDelegatedComparisons = 0;

NumIndependentAUCComparisons = 0;

NumIndependentStatComparisons = 0;

NumSignComparisons = 0;

NumOffsetComparisons = 0;

NumCoordinateComparisons = 0;

NumPrecisionComparisons = 0;

NumMetadataComparisons = 0;

NumDegenerateComparisons = 0;

NumHistoricalAUCComparisons = 0;

NumNominalStatComparisons = 0;

NumRestrictedComparisons = 0;

NumArchivedComparisons = 0;

NumInvalidCases = 0;


fprintf('Curve comparison validation\n');

fprintf('===========================\n\n');



%% 2. Test 1: Analytical constant curves

% For a constant curve, normalized AUC must equal
% the constant value, regardless of the integration
% interval or the number of integration coordinates.

CutoffCounts = [2,5,10,40,107];

SplitCounts = [2,5,10,100];


for K = CutoffCounts
    for M = SplitCounts

        X = linspace(0.025,1,K)';


        ConstantA = randn(1,M);

        ConstantB = randn(1,M);


        A = repmat(ConstantA,K,1);

        B = repmat(ConstantB,K,1);


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        Stats = GSPTB_CompareCurves( ...
            X,A,B,NumTrain,NumTest);


        ErrorA = AssertClose( ...
            Stats.AUCA,ConstantA(:),Tolerance);

        ErrorB = AssertClose( ...
            Stats.AUCB,ConstantB(:),Tolerance);


        ExpectedDifference = ...
            ConstantB(:)-ConstantA(:);


        ErrorD = AssertClose( ...
            Stats.AUCDifference, ...
            ExpectedDifference,Tolerance);


        MaxConstantError = max( ...
            [MaxConstantError,ErrorA,ErrorB,ErrorD]);


        NumConstantComparisons = ...
            NumConstantComparisons+3*M;
    end
end


Passed(1) = true;

fprintf('Test 1 passed: analytical constant curves.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumConstantComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxConstantError);



%% 3. Test 2: Analytical linear curves

% For Y = Intercept + Slope*X, normalized AUC is:
%
%   Intercept + Slope*(X(1)+X(end))/2.
%
% Trapezoidal integration is exact for linear
% functions, up to floating-point precision.

CutoffCounts = [2,5,10,40,107];

SplitCounts = [2,5,10,100];


for K = CutoffCounts
    for M = SplitCounts

        X = linspace(-0.25,1.75,K)';


        InterceptA = randn(1,M);

        InterceptB = randn(1,M);


        SlopeA = randn(1,M);

        SlopeB = randn(1,M);


        A = InterceptA+X*SlopeA;

        B = InterceptB+X*SlopeB;


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        Stats = GSPTB_CompareCurves( ...
            X,A,B,NumTrain,NumTest);


        Midpoint = (X(1)+X(end))/2;


        ExpectedA = ...
            (InterceptA+Midpoint*SlopeA)';

        ExpectedB = ...
            (InterceptB+Midpoint*SlopeB)';


        ErrorA = AssertClose( ...
            Stats.AUCA,ExpectedA,Tolerance);

        ErrorB = AssertClose( ...
            Stats.AUCB,ExpectedB,Tolerance);


        ErrorD = AssertClose( ...
            Stats.AUCDifference, ...
            ExpectedB-ExpectedA,Tolerance);


        MaxLinearError = max( ...
            [MaxLinearError,ErrorA,ErrorB,ErrorD]);


        NumLinearComparisons = ...
            NumLinearComparisons+3*M;
    end
end


Passed(2) = true;

fprintf('Test 2 passed: analytical linear curves.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumLinearComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxLinearError);



%% 4. Test 3: Nonuniform integration coordinates


%% 4.1. Explicit analytical example

X = [0;1;3];


A = [ ...
    0,2; ...
    2,4; ...
    4,6];


B = [ ...
    1,1; ...
    3,5; ...
    5,9];


NumTrain = [80;80];

NumTest = [20;20];


Stats = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest);


ExpectedA = [7/3;13/3];

ExpectedB = [10/3;17/3];


ErrorA = AssertClose( ...
    Stats.AUCA,ExpectedA,Tolerance);

ErrorB = AssertClose( ...
    Stats.AUCB,ExpectedB,Tolerance);


MaxNonuniformError = max(ErrorA,ErrorB);


NumNonuniformComparisons = 4;


%% 4.2. Random nonuniform integration grids

CutoffCounts = [3,5,10,40,107];

SplitCounts = [2,10,100];

NumRealizations = 10;


for K = CutoffCounts
    for M = SplitCounts
        for r = 1:NumRealizations

            X = [0;cumsum(0.01+rand(K-1,1))];


            X = X/X(end);


            A = randn(K,M);

            B = randn(K,M);


            NumTrain = 80*ones(M,1);

            NumTest = 20*ones(M,1);


            Stats = GSPTB_CompareCurves( ...
                X,A,B,NumTrain,NumTest);


            ExpectedA = IndependentAUC(X,A);

            ExpectedB = IndependentAUC(X,B);


            ErrorA = AssertClose( ...
                Stats.AUCA,ExpectedA,Tolerance);

            ErrorB = AssertClose( ...
                Stats.AUCB,ExpectedB,Tolerance);


            MaxNonuniformError = max( ...
                [MaxNonuniformError,ErrorA,ErrorB]);


            NumNonuniformComparisons = ...
                NumNonuniformComparisons+2*M;
        end
    end
end


Passed(3) = true;

fprintf('Test 3 passed: nonuniform coordinates.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumNonuniformComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxNonuniformError);



%% 5. Test 4: Exact delegated computation

% Verify exact agreement with direct calls to the
% previously validated computational functions.
%
% Both native-precision AUC vectors and all fields
% inherited from the corrected resampled t-test
% must be reproduced exactly.

CutoffCounts = [2,5,40,107];

SplitCounts = [2,5,10,100];

AlphaValues = [0.01,0.05,0.10];


NumDelegatedConfigurations = 0;

NumDelegatedStatFields = 0;


for K = CutoffCounts
    for M = SplitCounts
        for Alpha = AlphaValues

            X = linspace(0.025,1,K)';


            A = randn(K,M);

            B = randn(K,M);


            NumTrain = 700+randi([0,3],M,1);

            NumTest = 875-NumTrain;


            Stats = GSPTB_CompareCurves( ...
                X,A,B,NumTrain,NumTest,Alpha);


            ExpectedA = ...
                GSPTB_ComputeNormalizedAUC(X,A,1);

            ExpectedB = ...
                GSPTB_ComputeNormalizedAUC(X,B,1);


            ExpectedA = ExpectedA(:);

            ExpectedB = ExpectedB(:);


            assert(isequal(Stats.AUCA,ExpectedA), ...
                'Reference AUC differs from delegated call.');

            assert(isequal(Stats.AUCB,ExpectedB), ...
                'Alternative AUC differs from delegated call.');


            Expected = GSPTB_CorrectedResampledTTest( ...
                ExpectedA,ExpectedB, ...
                NumTrain,NumTest,Alpha);


            NumFields = AssertInheritedFields( ...
                Stats,Expected);


            NumDelegatedComparisons = ...
                NumDelegatedComparisons+2*M;


            NumDelegatedStatFields = ...
                NumDelegatedStatFields+NumFields;


            NumDelegatedConfigurations = ...
                NumDelegatedConfigurations+1;
        end
    end
end


Passed(4) = true;

fprintf('Test 4 passed: delegated computation.\n');

fprintf('  Configurations: %d\n', ...
    NumDelegatedConfigurations);

fprintf('  Exact AUC comparisons: %d\n', ...
    NumDelegatedComparisons);

fprintf('  Exact inherited field comparisons: %d\n', ...
    NumDelegatedStatFields);



%% 6. Test 5: Independent end-to-end computation

% Independently compute:
%
%   - Normalized AUC using scalar trapezoidal sums.
%   - Paired differences.
%   - Sample variance using explicit scalar sums.
%   - Realized resampling correction.
%   - Corrected standard error.
%   - Corrected t-statistic.
%   - Two-sided p-value using betainc.
%   - Confidence interval.
%
% Confidence interval quantiles use MATLAB tinv.

CutoffCounts = [2,5,10,40,107];

SplitCounts = [2,5,10,25,100];

NumRealizations = 10;


for K = CutoffCounts
    for M = SplitCounts
        for r = 1:NumRealizations

            X = [0;cumsum(0.1+rand(K-1,1))];

            X = X/X(end);


            A = 0.1*randn(K,M);

            B = A+0.01+0.05*randn(K,M);


            NumTrain = 700+randi([0,3],M,1);

            NumTest = 875-NumTrain;


            Alpha = 0.05;


            Stats = GSPTB_CompareCurves( ...
                X,A,B,NumTrain,NumTest,Alpha);


            ExpectedA = IndependentAUC(X,A);

            ExpectedB = IndependentAUC(X,B);


            ErrorA = AssertClose( ...
                Stats.AUCA,ExpectedA,Tolerance);

            ErrorB = AssertClose( ...
                Stats.AUCB,ExpectedB,Tolerance);


            MaxIndependentAUCError = max( ...
                [MaxIndependentAUCError,ErrorA,ErrorB]);


            Expected = IndependentStatistics( ...
                ExpectedA,ExpectedB, ...
                NumTrain,NumTest,Alpha);


            [Error,NumValues] = AssertStatFields( ...
                Stats,Expected,StatTolerance);


            MaxIndependentStatError = max( ...
                MaxIndependentStatError,Error);


            NumIndependentAUCComparisons = ...
                NumIndependentAUCComparisons+2*M;


            NumIndependentStatComparisons = ...
                NumIndependentStatComparisons+NumValues;
        end
    end
end


Passed(5) = true;

fprintf('Test 5 passed: independent computation.\n');

fprintf('  Independent AUC comparisons: %d\n', ...
    NumIndependentAUCComparisons);

fprintf('  Independent statistical comparisons: %d\n', ...
    NumIndependentStatComparisons);

fprintf('  Maximum AUC error: %.12g\n', ...
    MaxIndependentAUCError);

fprintf('  Maximum statistical error: %.12g\n', ...
    MaxIndependentStatError);



%% 7. Test 6: Difference orientation

% Exchanging the reference and alternative curves
% must reverse the paired differences, mean
% difference, t-statistic and confidence interval.
%
% The variance, corrected standard error and
% two-sided p-value must remain unchanged.

CutoffCounts = [2,5,40,107];

SplitCounts = [2,10,100];

NumRealizations = 10;


for K = CutoffCounts
    for M = SplitCounts
        for r = 1:NumRealizations

            X = linspace(0.025,1,K)';


            A = 0.1*randn(K,M);

            B = 0.1*randn(K,M)+0.02;


            NumTrain = 80*ones(M,1);

            NumTest = 20*ones(M,1);


            Forward = GSPTB_CompareCurves( ...
                X,A,B,NumTrain,NumTest);

            Reverse = GSPTB_CompareCurves( ...
                X,B,A,NumTrain,NumTest);


            assert(isequal(Forward.AUCA,Reverse.AUCB), ...
                'Reference AUC was not exchanged.');

            assert(isequal(Forward.AUCB,Reverse.AUCA), ...
                'Alternative AUC was not exchanged.');


            assert(isequal( ...
                Forward.AUCDifference, ...
                -Reverse.AUCDifference), ...
                'Paired AUC differences did not reverse.');


            Actual = [ ...
                Forward.MeanA; ...
                Forward.MeanB; ...
                Forward.MeanDifference; ...
                Forward.StdDifference; ...
                Forward.VarianceDifference; ...
                Forward.Correction; ...
                Forward.SE; ...
                Forward.T; ...
                Forward.DF; ...
                Forward.P; ...
                Forward.CI(:)];


            Expected = [ ...
                Reverse.MeanB; ...
                Reverse.MeanA; ...
                -Reverse.MeanDifference; ...
                Reverse.StdDifference; ...
                Reverse.VarianceDifference; ...
                Reverse.Correction; ...
                Reverse.SE; ...
                -Reverse.T; ...
                Reverse.DF; ...
                Reverse.P; ...
                -flipud(Reverse.CI(:))];


            Error = AssertClose( ...
                Actual,Expected,Tolerance);


            MaxSignError = max(MaxSignError,Error);


            NumSignComparisons = ...
                NumSignComparisons+3*M+numel(Actual);
        end
    end
end


Passed(6) = true;

fprintf('Test 6 passed: difference orientation.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumSignComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxSignError);



%% 8. Test 7: Common additive curve invariance

% Adding an identical curve to A and B changes
% their individual AUCs but not their paired
% AUC differences.
%
% The common added curve may vary across both
% spectral cutoffs and resampling iterations.

CutoffCounts = [2,5,40,107];

SplitCounts = [5,10,100];

OffsetScales = [0.01,0.1,1,10];


for K = CutoffCounts
    for M = SplitCounts

        X = linspace(0.025,1,K)';


        A = 0.1*randn(K,M);

        B = A+0.02+0.1*randn(K,M);


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        Reference = GSPTB_CompareCurves( ...
            X,A,B,NumTrain,NumTest);


        for Scale = OffsetScales

            CommonCurve = Scale*randn(K,M);


            Shifted = GSPTB_CompareCurves( ...
                X,A+CommonCurve,B+CommonCurve, ...
                NumTrain,NumTest);


            CommonAUC = IndependentAUC( ...
                X,CommonCurve);


            ErrorA = AssertClose( ...
                Shifted.AUCA, ...
                Reference.AUCA+CommonAUC, ...
                Tolerance);

            ErrorB = AssertClose( ...
                Shifted.AUCB, ...
                Reference.AUCB+CommonAUC, ...
                Tolerance);


            ErrorD = AssertClose( ...
                Shifted.AUCDifference, ...
                Reference.AUCDifference,Tolerance);


            [ErrorS,NumValues] = AssertContrastFields( ...
                Shifted,Reference,StatTolerance);


            MaxOffsetError = max( ...
                [MaxOffsetError, ...
                 ErrorA,ErrorB,ErrorD,ErrorS]);


            NumOffsetComparisons = ...
                NumOffsetComparisons+3*M+NumValues;
        end
    end
end


Passed(7) = true;

fprintf('Test 7 passed: common additive curves.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumOffsetComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxOffsetError);



%% 9. Test 8: Spectral coordinate affine invariance

% Normalized AUC is invariant to positive affine
% transformations of the integration coordinates:
%
%   XNew = Scale*X+Offset, Scale > 0.
%
% Integration metadata must nevertheless reflect
% the transformed coordinates.

CutoffCounts = [2,5,40,107];

SplitCounts = [5,10,100];


Transformations = [ ...
    0.1,0; ...
    1,10; ...
    10,0; ...
    2,-3; ...
    100,25];


for K = CutoffCounts
    for M = SplitCounts

        X = linspace(0.025,1,K)';


        A = 0.1*randn(K,M);

        B = A+0.01+0.05*randn(K,M);


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        Reference = GSPTB_CompareCurves( ...
            X,A,B,NumTrain,NumTest);


        for i = 1:size(Transformations,1)

            Scale = Transformations(i,1);

            Offset = Transformations(i,2);


            XNew = Scale*X+Offset;


            Transformed = GSPTB_CompareCurves( ...
                XNew,A,B,NumTrain,NumTest);


            ErrorA = AssertClose( ...
                Transformed.AUCA, ...
                Reference.AUCA,Tolerance);

            ErrorB = AssertClose( ...
                Transformed.AUCB, ...
                Reference.AUCB,Tolerance);


            ErrorD = AssertClose( ...
                Transformed.AUCDifference, ...
                Reference.AUCDifference,Tolerance);


            [ErrorS,NumValues] = AssertStatFields( ...
                Transformed,Reference,StatTolerance);


            assert(isequal(Transformed.X,XNew), ...
                'Transformed coordinates were not retained.');


            assert(isequal( ...
                Transformed.IntegrationBounds, ...
                [XNew(1),XNew(end)]), ...
                'Transformed integration bounds differ.');


            ErrorRange = AssertClose( ...
                Transformed.IntegrationRange, ...
                Scale*Reference.IntegrationRange, ...
                Tolerance);


            MaxCoordinateError = max( ...
                [MaxCoordinateError,ErrorA,ErrorB, ...
                 ErrorD,ErrorS,ErrorRange]);


            NumCoordinateComparisons = ...
                NumCoordinateComparisons+ ...
                3*M+NumValues+K+3;
        end
    end
end


Passed(8) = true;

fprintf('Test 8 passed: affine coordinate invariance.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumCoordinateComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxCoordinateError);



%% 10. Test 9: Numerical precision

% Verify all four single/double input combinations.
%
% AUC precision must follow the corresponding
% curve matrix. Paired differences and inference
% must always use double precision.

CutoffCounts = [2,5,40,107];

SplitCounts = [5,10,100];

PrecisionTypes = {'single','double'};


NumPrecisionConfigurations = 0;

NumPrecisionStatFields = 0;


for K = CutoffCounts
    for M = SplitCounts

        X = linspace(0.025,1,K)';


        ADouble = 0.1*randn(K,M);

        BDouble = ADouble+0.01+0.05*randn(K,M);


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        DoubleReference = GSPTB_CompareCurves( ...
            X,ADouble,BDouble,NumTrain,NumTest);


        for i = 1:numel(PrecisionTypes)
            for j = 1:numel(PrecisionTypes)

                A = cast(ADouble,PrecisionTypes{i});

                B = cast(BDouble,PrecisionTypes{j});


                Stats = GSPTB_CompareCurves( ...
                    X,A,B,NumTrain,NumTest);


                assert(isa(Stats.AUCA,PrecisionTypes{i}), ...
                    'Reference AUC precision was not preserved.');

                assert(isa(Stats.AUCB,PrecisionTypes{j}), ...
                    'Alternative AUC precision was not preserved.');


                assert(isa(Stats.AUCDifference,'double'), ...
                    'Paired differences must use double precision.');


                ExpectedA = ...
                    GSPTB_ComputeNormalizedAUC(X,A,1);

                ExpectedB = ...
                    GSPTB_ComputeNormalizedAUC(X,B,1);


                ExpectedA = ExpectedA(:);

                ExpectedB = ExpectedB(:);


                assert(isequal(Stats.AUCA,ExpectedA), ...
                    'Native reference AUC differs.');

                assert(isequal(Stats.AUCB,ExpectedB), ...
                    'Native alternative AUC differs.');


                ExpectedDifference = ...
                    double(ExpectedB)-double(ExpectedA);


                assert(isequal( ...
                    Stats.AUCDifference,ExpectedDifference), ...
                    'Double-precision subtraction differs.');


                Expected = GSPTB_CorrectedResampledTTest( ...
                    ExpectedA,ExpectedB,NumTrain,NumTest);


                NumFields = AssertInheritedFields( ...
                    Stats,Expected);


                ErrorA = AssertClose( ...
                    double(Stats.AUCA), ...
                    DoubleReference.AUCA, ...
                    PrecisionTolerance);

                ErrorB = AssertClose( ...
                    double(Stats.AUCB), ...
                    DoubleReference.AUCB, ...
                    PrecisionTolerance);


                ErrorD = AssertClose( ...
                    Stats.AUCDifference, ...
                    DoubleReference.AUCDifference, ...
                    PrecisionTolerance);


                MaxPrecisionError = max( ...
                    [MaxPrecisionError,ErrorA,ErrorB,ErrorD]);


                NumPrecisionComparisons = ...
                    NumPrecisionComparisons+3*M;


                NumPrecisionStatFields = ...
                    NumPrecisionStatFields+NumFields;


                NumPrecisionConfigurations = ...
                    NumPrecisionConfigurations+1;
            end
        end
    end
end


Passed(9) = true;

fprintf('Test 9 passed: numerical precision.\n');

fprintf('  Precision configurations: %d\n', ...
    NumPrecisionConfigurations);

fprintf('  Exact AUC and difference comparisons: %d\n', ...
    NumPrecisionComparisons);

fprintf('  Exact inherited field comparisons: %d\n', ...
    NumPrecisionStatFields);

fprintf('  Maximum single-double discrepancy: %.12g\n', ...
    MaxPrecisionError);



%% 11. Test 10: Output fields and metadata

K = 40;

M = 100;


X = (0.025:0.025:1)';


A = 0.1*randn(K,M);

B = A+0.01+0.05*randn(K,M);


NumTrain = 700+randi([0,3],M,1);

NumTest = 875-NumTrain;


Stats = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest);


%% 11.1. Output field names

ExpectedFields = { ...
    'NumSplits'; ...
    'MeanA'; ...
    'MeanB'; ...
    'MeanDifference'; ...
    'StdDifference'; ...
    'VarianceDifference'; ...
    'Correction'; ...
    'SE'; ...
    'T'; ...
    'DF'; ...
    'P'; ...
    'CI'; ...
    'Alpha'; ...
    'CorrectionInfo'; ...
    'AUCA'; ...
    'AUCB'; ...
    'AUCDifference'; ...
    'X'; ...
    'NumCutoffs'; ...
    'IntegrationBounds'; ...
    'IntegrationRange'};


assert(isstruct(Stats) && isscalar(Stats), ...
    'Output must be a scalar structure.');


assert(isequal( ...
    sort(fieldnames(Stats)),sort(ExpectedFields)), ...
    'Unexpected output fields.');


NumMetadataComparisons = numel(ExpectedFields);


%% 11.2. Integration metadata

assert(isequal(Stats.X,X), ...
    'Integration coordinates differ.');

assert(Stats.NumCutoffs == K, ...
    'Incorrect number of integration coordinates.');

assert(Stats.NumSplits == M, ...
    'Incorrect number of resampling iterations.');

assert(isequal(Stats.IntegrationBounds,[X(1),X(end)]), ...
    'Incorrect integration bounds.');

assert(Stats.IntegrationRange == X(end)-X(1), ...
    'Incorrect integration range.');

assert(isequal(size(Stats.AUCA),[M,1]), ...
    'Incorrect reference AUC dimensions.');

assert(isequal(size(Stats.AUCB),[M,1]), ...
    'Incorrect alternative AUC dimensions.');

assert(isequal(size(Stats.AUCDifference),[M,1]), ...
    'Incorrect paired difference dimensions.');

assert(Stats.DF == M-1, ...
    'Incorrect degrees of freedom.');

assert(Stats.Alpha == 0.05, ...
    'Incorrect default alpha.');


NumMetadataComparisons = NumMetadataComparisons+10;


%% 11.3. Default and explicit alpha

Explicit = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest,0.05);

EmptyAlpha = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest,[]);


assert(isequaln(Stats,Explicit), ...
    'Default and explicit alpha differ.');

assert(isequaln(Stats,EmptyAlpha), ...
    'Default and empty alpha differ.');


NumMetadataComparisons = NumMetadataComparisons+2;


%% 11.4. Input vector orientations

RowCoordinates = GSPTB_CompareCurves( ...
    X',A,B,NumTrain,NumTest);

RowPartitions = GSPTB_CompareCurves( ...
    X,A,B,NumTrain',NumTest');

AllRows = GSPTB_CompareCurves( ...
    X',A,B,NumTrain',NumTest');


assert(isequaln(Stats,RowCoordinates), ...
    'Integration coordinate orientation affects output.');

assert(isequaln(Stats,RowPartitions), ...
    'Partition orientation affects output.');

assert(isequaln(Stats,AllRows), ...
    'Combined input orientation affects output.');


NumMetadataComparisons = NumMetadataComparisons+3;


%% 11.5. Alternative confidence levels

AlphaValues = [0.01,0.05,0.10];


for Alpha = AlphaValues

    Current = GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,Alpha);


    assert(Current.Alpha == Alpha, ...
        'Requested alpha was not retained.');


    assert(Current.P == Stats.P, ...
        'Two-sided p-value depends on alpha.');


    assert(Current.T == Stats.T, ...
        'Test statistic depends on alpha.');


    NumMetadataComparisons = ...
        NumMetadataComparisons+3;
end


Passed(10) = true;

fprintf('Test 10 passed: output fields and metadata.\n');

fprintf('  Output fields: %d\n',numel(fieldnames(Stats)));

fprintf('  Metadata and interface checks: %d\n', ...
    NumMetadataComparisons);



%% 12. Test 11: Degenerate comparisons


%% 12.1. Identical performance curves

CutoffCounts = [2,5,40,107];

SplitCounts = [2,5,10,100];


for K = CutoffCounts
    for M = SplitCounts

        X = linspace(0.025,1,K)';


        A = randn(K,M);


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        Stats = GSPTB_CompareCurves( ...
            X,A,A,NumTrain,NumTest);


        assert(all(Stats.AUCDifference == 0), ...
            'Identical curves produced nonzero differences.');

        assert(Stats.MeanDifference == 0, ...
            'Identical curves produced a nonzero mean difference.');

        assert(Stats.VarianceDifference == 0, ...
            'Identical curves produced nonzero variance.');

        assert(Stats.StdDifference == 0, ...
            'Identical curves produced nonzero standard deviation.');

        assert(Stats.SE == 0, ...
            'Identical curves produced nonzero standard error.');

        assert(Stats.T == 0, ...
            'Incorrect zero-difference t-statistic.');

        assert(Stats.P == 1, ...
            'Incorrect zero-difference p-value.');

        assert(all(Stats.CI == 0), ...
            'Incorrect zero-difference confidence interval.');


        NumDegenerateComparisons = ...
            NumDegenerateComparisons+1;
    end
end


%% 12.2. Distinct curves with identical AUC

% Use exactly representable values and coordinates.

X = [0;0.5;1];


A = repmat([0;1;0],1,10);

B = repmat([1;0;1],1,10);


NumTrain = 80*ones(10,1);

NumTest = 20*ones(10,1);


Stats = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest);


assert(~isequal(A,B), ...
    'The two test curves must be distinct.');

assert(isequal(Stats.AUCA,Stats.AUCB), ...
    'Equal-area curves produced different AUCs.');

assert(Stats.T == 0 && Stats.P == 1, ...
    'Equal-area curves produced incorrect inference.');


NumDegenerateComparisons = ...
    NumDegenerateComparisons+1;


%% 12.3. Constant nonzero AUC differences

% Binary-exact coordinates and constant values
% ensure exactly constant integrated differences.

X = [0;0.25;0.5;0.75;1];


DifferenceValues = [-0.5,-0.125,0.125,0.5];

SplitCounts = [2,5,10,100];


for M = SplitCounts
    for Difference = DifferenceValues

        A = zeros(numel(X),M);

        B = Difference*ones(numel(X),M);


        NumTrain = 80*ones(M,1);

        NumTest = 20*ones(M,1);


        Stats = GSPTB_CompareCurves( ...
            X,A,B,NumTrain,NumTest);


        assert(all(Stats.AUCDifference == Difference), ...
            'Expected constant paired AUC differences.');

        assert(Stats.MeanDifference == Difference, ...
            'Incorrect constant mean difference.');

        assert(Stats.VarianceDifference == 0, ...
            'Constant differences produced nonzero variance.');

        assert(Stats.SE == 0, ...
            'Constant differences produced nonzero SE.');

        assert(Stats.T == sign(Difference)*Inf, ...
            'Incorrect constant-difference t-statistic.');

        assert(Stats.P == 0, ...
            'Incorrect constant-difference p-value.');

        assert(all(Stats.CI == Difference), ...
            'Incorrect constant-difference interval.');


        NumDegenerateComparisons = ...
            NumDegenerateComparisons+1;
    end
end


Passed(11) = true;

fprintf('Test 11 passed: degenerate comparisons.\n');

fprintf('  Degenerate configurations: %d\n', ...
    NumDegenerateComparisons);



%% 13. Test 12: Paper 3 spectral grids

% Use synthetic performance curves with the
% integration dimensions encountered in Paper 3.
%
% Compare AUCs against the direct historical
% trapezoidal integration expression.
%
% Nominal partition sizes are used here to isolate
% numerical compatibility from the intentional
% realized-ratio correction.

NominalFractions = (0.025:0.025:1)';


NumRegions = 216;

KValues = unique([5:2:NumRegions,NumRegions])';

ActualFractions = KValues/NumRegions;


M = 100;


NumTrain = 700*ones(M,1);

NumTest = 175*ones(M,1);


Alpha = 0.05;


% Columns:
%
%   Configuration name
%   Integration coordinates
%   Input precision
%   Number of synthetic comparisons

Configurations = {

    'Layer 1: Scale 1 cortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 2 cortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 3 cortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 4 cortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 1 with subcortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 2 with subcortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 3 with subcortex', ...
    NominalFractions,'double',4;

    'Layer 1: Scale 4 with subcortex', ...
    NominalFractions,'double',4;

    'Layer 2: native precision', ...
    ActualFractions,'single',16;

    'Layer 3: harmonic bases', ...
    ActualFractions,'double',20;

    'Layer 4: affinity graphs', ...
    ActualFractions,'double',24;

    'Layer 5: graph operators', ...
    ActualFractions,'double',24;

    'Layer 6A: spectral filters', ...
    ActualFractions,'double',16;

    'Layer 7: full spectral interval', ...
    ActualFractions,'double',24;

    'Layer 7: restricted spectral interval', ...
    ActualFractions(1:end-1),'double',24

    };


NumHistoricalConfigurations = 0;


for i = 1:size(Configurations,1)

    Name = Configurations{i,1};

    X = Configurations{i,2};

    Precision = Configurations{i,3};

    NumRealizations = Configurations{i,4};


    K = numel(X);


    for r = 1:NumRealizations

        % Mimic the native single-precision storage
        % of prediction results before any explicit
        % double-precision conversion.

        A = single(0.05+0.1*randn(K,M));

        B = single(double(A)+0.01+0.05*randn(K,M));


        A = cast(A,Precision);

        B = cast(B,Precision);


        Stats = GSPTB_CompareCurves( ...
            X,A,B,NumTrain,NumTest,Alpha);


        HistoricalA = ...
            trapz(X,A,1)/(X(end)-X(1));

        HistoricalB = ...
            trapz(X,B,1)/(X(end)-X(1));


        HistoricalA = HistoricalA(:);

        HistoricalB = HistoricalB(:);


        assert(isequal(Stats.AUCA,HistoricalA), ...
            'Historical reference AUC differs: %s.',Name);

        assert(isequal(Stats.AUCB,HistoricalB), ...
            'Historical alternative AUC differs: %s.',Name);


        ErrorA = max(abs( ...
            double(Stats.AUCA)-double(HistoricalA)));

        ErrorB = max(abs( ...
            double(Stats.AUCB)-double(HistoricalB)));


        MaxHistoricalAUCError = max( ...
            [MaxHistoricalAUCError,ErrorA,ErrorB]);


        NumHistoricalAUCComparisons = ...
            NumHistoricalAUCComparisons+2*M;


        % Evaluate the conventional nominal-ratio
        % corrected t-test expression.
        %
        % Convert AUCs to double before subtraction
        % to match our standardized inference.

        Differences = ...
            double(HistoricalB)-double(HistoricalA);


        MeanDifference = mean(Differences);

        VarianceDifference = var(Differences,0);


        Correction = 1/M+0.25;


        SE = sqrt(Correction*VarianceDifference);

        T = MeanDifference/SE;

        P = 2*(1-tcdf(abs(T),M-1));


        Actual = [ ...
            Stats.MeanDifference; ...
            Stats.VarianceDifference; ...
            Stats.Correction; ...
            Stats.SE; ...
            Stats.T; ...
            Stats.P];


        Expected = [ ...
            MeanDifference; ...
            VarianceDifference; ...
            Correction; ...
            SE; ...
            T; ...
            P];


        Error = AssertClose( ...
            Actual,Expected,Tolerance);


        MaxNominalStatError = max( ...
            MaxNominalStatError,Error);


        NumNominalStatComparisons = ...
            NumNominalStatComparisons+numel(Actual);


        NumHistoricalConfigurations = ...
            NumHistoricalConfigurations+1;
    end


    fprintf('  %s: %d comparisons, %d cutoffs.\n', ...
        Name,NumRealizations,K);
end


Passed(12) = true;

fprintf('Test 12 passed: Paper 3 spectral grids.\n');

fprintf('  Synthetic curve comparisons: %d\n', ...
    NumHistoricalConfigurations);

fprintf('  Exact historical AUC comparisons: %d\n', ...
    NumHistoricalAUCComparisons);

fprintf('  Nominal statistical comparisons: %d\n', ...
    NumNominalStatComparisons);

fprintf('  Maximum historical AUC error: %.12g\n', ...
    MaxHistoricalAUCError);

fprintf('  Maximum nominal statistical error: %.12g\n', ...
    MaxNominalStatError);



%% 14. Test 13: Restricted intervals and partitions


%% 14.1. Load archived prediction partitions

SplitFile = fullfile( ...
    Root,'Paper3_PredictionSplits.mat');


assert(isfile(SplitFile), ...
    'Archived prediction partition file was not found.');


Loaded = load(SplitFile,'PredSplits');


assert(isfield(Loaded,'PredSplits'), ...
    'PredSplits is missing from the archived file.');


PredSplits = Loaded.PredSplits;


assert(isstruct(PredSplits) && isscalar(PredSplits), ...
    'PredSplits must be a scalar structure.');


assert(all(isfield(PredSplits,{'tt','leftout'})), ...
    'Missing archived outer partition fields.');


assert(iscell(PredSplits.tt) && ...
    isvector(PredSplits.tt) && ...
    iscell(PredSplits.leftout) && ...
    isvector(PredSplits.leftout), ...
    'Invalid archived outer partition structure.');


NumSubjects = 875;

M = numel(PredSplits.tt);


assert(M == 100, ...
    'Expected 100 archived outer partitions.');


assert(numel(PredSplits.leftout) == M, ...
    'Training and test partition counts differ.');


NumTrain = zeros(M,1);

NumTest = zeros(M,1);


for m = 1:M

    Train = PartitionIndices( ...
        PredSplits.tt{m},NumSubjects);

    Test = PartitionIndices( ...
        PredSplits.leftout{m},NumSubjects);


    assert(isempty(intersect(Train,Test)), ...
        'Archived training and test partitions overlap.');

    assert(isequal( ...
        sort([Train;Test]),(1:NumSubjects)'), ...
        'Archived partition does not cover the full cohort.');


    NumTrain(m) = numel(Train);

    NumTest(m) = numel(Test);
end


ExpectedSizes = [ ...
    700,175; ...
    701,174; ...
    702,173; ...
    703,172];


ExpectedCounts = [52;35;9;4];


ObservedCounts = zeros(4,1);


for i = 1:size(ExpectedSizes,1)

    ObservedCounts(i) = nnz( ...
        NumTrain == ExpectedSizes(i,1) & ...
        NumTest == ExpectedSizes(i,2));
end


assert(isequal(ObservedCounts,ExpectedCounts), ...
    'Unexpected archived partition-size distribution.');


%% 14.2. Construct terminal-sensitive curves

NumRegions = 216;

KValues = unique([5:2:NumRegions,NumRegions])';

X = KValues/NumRegions;


K = numel(X);


A = 0.1*randn(K,M);

B = A+0.01+0.05*randn(K,M);


% Deliberately introduce a substantial terminal
% difference so that full and restricted intervals
% produce distinguishable results.

B(end,:) = B(end,:)+5;


Full = GSPTB_CompareCurves( ...
    X,A,B,NumTrain,NumTest);


Selected = 1:K-1;


Restricted = GSPTB_CompareCurves( ...
    X(Selected),A(Selected,:),B(Selected,:), ...
    NumTrain,NumTest);


assert(Full.NumCutoffs == 107, ...
    'Unexpected full integration grid.');

assert(Restricted.NumCutoffs == 106, ...
    'Unexpected restricted integration grid.');


assert(Restricted.IntegrationBounds(2) < ...
    Full.IntegrationBounds(2), ...
    'Restricted integration interval was not retained.');


assert(abs(Full.MeanDifference- ...
    Restricted.MeanDifference) > 0.005, ...
    'Terminal-sensitive test did not distinguish intervals.');


%% 14.3. Independent full and restricted AUCs

ExpectedFullA = IndependentAUC(X,A);

ExpectedFullB = IndependentAUC(X,B);


ExpectedRestrictedA = IndependentAUC( ...
    X(Selected),A(Selected,:));

ExpectedRestrictedB = IndependentAUC( ...
    X(Selected),B(Selected,:));


Error1 = AssertClose( ...
    Full.AUCA,ExpectedFullA,Tolerance);

Error2 = AssertClose( ...
    Full.AUCB,ExpectedFullB,Tolerance);

Error3 = AssertClose( ...
    Restricted.AUCA,ExpectedRestrictedA,Tolerance);

Error4 = AssertClose( ...
    Restricted.AUCB,ExpectedRestrictedB,Tolerance);


MaxRestrictedError = max( ...
    [MaxRestrictedError,Error1,Error2,Error3,Error4]);


NumRestrictedComparisons = ...
    NumRestrictedComparisons+4*M;


%% 14.4. Undefined terminal values

% Mimic a joint feature that is undefined at the
% terminal spectral cutoff.

BUndefined = B;

BUndefined(end,:) = NaN;


AssertRejected(@() GSPTB_CompareCurves( ...
    X,A,BUndefined,NumTrain,NumTest), ...
    'Undefined terminal feature without interval selection');


ExplicitlyRestricted = GSPTB_CompareCurves( ...
    X(Selected),A(Selected,:), ...
    BUndefined(Selected,:),NumTrain,NumTest);


assert(isequaln(Restricted,ExplicitlyRestricted), ...
    'Explicit terminal exclusion changed valid results.');


NumRestrictedComparisons = ...
    NumRestrictedComparisons+1;


%% 14.5. Archived full-cohort correction

ExpectedCorrection = 1/M+ ...
    sum(ExpectedCounts.* ...
    (ExpectedSizes(:,2)./ExpectedSizes(:,1)))/M;


Error = AssertClose( ...
    Full.Correction,ExpectedCorrection,Tolerance);


MaxArchivedError = max(MaxArchivedError,Error);


ExpectedFull = IndependentStatistics( ...
    ExpectedFullA,ExpectedFullB, ...
    NumTrain,NumTest,0.05);


ExpectedRestricted = IndependentStatistics( ...
    ExpectedRestrictedA,ExpectedRestrictedB, ...
    NumTrain,NumTest,0.05);


[ErrorFull,NumFull] = AssertStatFields( ...
    Full,ExpectedFull,StatTolerance);

[ErrorRestricted,NumRestricted] = AssertStatFields( ...
    Restricted,ExpectedRestricted,StatTolerance);


MaxArchivedError = max( ...
    [MaxArchivedError,ErrorFull,ErrorRestricted]);


NumArchivedComparisons = ...
    NumArchivedComparisons+1+NumFull+NumRestricted;


%% 14.6. Nominal versus realized correction

Nominal = GSPTB_CompareCurves( ...
    X,A,B,700*ones(M,1),175*ones(M,1));


assert(isequal(Full.AUCA,Nominal.AUCA), ...
    'Partition sizes changed reference AUCs.');

assert(isequal(Full.AUCB,Nominal.AUCB), ...
    'Partition sizes changed alternative AUCs.');

assert(isequal(Full.AUCDifference,Nominal.AUCDifference), ...
    'Partition sizes changed paired AUC differences.');

assert(Full.MeanDifference == Nominal.MeanDifference, ...
    'Partition sizes changed the mean difference.');

assert(Full.VarianceDifference == Nominal.VarianceDifference, ...
    'Partition sizes changed the difference variance.');


ExpectedSERatio = sqrt(ExpectedCorrection/0.26);


Error = AssertClose( ...
    Full.SE/Nominal.SE,ExpectedSERatio,Tolerance);


MaxArchivedError = max(MaxArchivedError,Error);


RelativeSEChange = ...
    100*(Full.SE/Nominal.SE-1);


NumArchivedComparisons = ...
    NumArchivedComparisons+3*M+3;


%% 14.7. Explicit resampling subset

% Select the same resampling iterations from both
% performance matrices and both partition vectors.

Subset = sort(randperm(M,60));


SubsetStats = GSPTB_CompareCurves( ...
    X,A(:,Subset),B(:,Subset), ...
    NumTrain(Subset),NumTest(Subset));


assert(SubsetStats.NumSplits == 60, ...
    'Incorrect subset size.');

assert(SubsetStats.DF == 59, ...
    'Incorrect subset degrees of freedom.');


assert(isequal( ...
    SubsetStats.AUCA,Full.AUCA(Subset)), ...
    'Reference AUCs changed after column selection.');

assert(isequal( ...
    SubsetStats.AUCB,Full.AUCB(Subset)), ...
    'Alternative AUCs changed after column selection.');


ExpectedSubsetCorrection = 1/60+ ...
    mean(NumTest(Subset)./NumTrain(Subset));


Error = AssertClose( ...
    SubsetStats.Correction, ...
    ExpectedSubsetCorrection,Tolerance);


ExpectedSubset = IndependentStatistics( ...
    ExpectedFullA(Subset),ExpectedFullB(Subset), ...
    NumTrain(Subset),NumTest(Subset),0.05);


[ErrorSubset,NumSubset] = AssertStatFields( ...
    SubsetStats,ExpectedSubset,StatTolerance);


MaxArchivedError = max( ...
    [MaxArchivedError,Error,ErrorSubset]);


NumArchivedComparisons = ...
    NumArchivedComparisons+120+3+NumSubset;


Passed(13) = true;

fprintf('Test 13 passed: restricted intervals and partitions.\n');

fprintf('  Archived participants: %d\n',NumSubjects);

fprintf('  Archived outer partitions: %d\n',M);

fprintf('  Full integration cutoffs: %d\n',Full.NumCutoffs);

fprintf('  Restricted integration cutoffs: %d\n', ...
    Restricted.NumCutoffs);

fprintf('  Full integration bounds: [%.12g, %.12g]\n', ...
    Full.IntegrationBounds);

fprintf('  Restricted integration bounds: [%.12g, %.12g]\n', ...
    Restricted.IntegrationBounds);

fprintf('  Full mean difference: %.12g\n', ...
    Full.MeanDifference);

fprintf('  Restricted mean difference: %.12g\n', ...
    Restricted.MeanDifference);

fprintf('  Nominal correction: %.12g\n',Nominal.Correction);

fprintf('  Realized correction: %.12g\n',Full.Correction);

fprintf('  Relative SE change: %.8f%%\n',RelativeSEChange);

fprintf('  Subset correction: %.12g\n', ...
    SubsetStats.Correction);

fprintf('  Subset degrees of freedom: %d\n', ...
    SubsetStats.DF);

fprintf('  Restricted interval comparisons: %d\n', ...
    NumRestrictedComparisons);

fprintf('  Archived partition comparisons: %d\n', ...
    NumArchivedComparisons);

fprintf('  Maximum restricted interval error: %.12g\n', ...
    MaxRestrictedError);

fprintf('  Maximum archived partition error: %.12g\n', ...
    MaxArchivedError);



%% 15. Test 14: Invalid input rejection

X = [0;0.5;1];


A = [ ...
    0.01,0.02; ...
    0.02,0.03; ...
    0.03,0.04];


B = [ ...
    0.02,0.03; ...
    0.03,0.05; ...
    0.04,0.06];


NumTrain = [80;80];

NumTest = [20;20];


InvalidCases = {

    'Missing partition sizes', ...
    @() GSPTB_CompareCurves(X,A,B);

    'Too many inputs', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,0.05,1);

    'Empty integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        [],A,B,NumTrain,NumTest);

    'Single integration coordinate', ...
    @() GSPTB_CompareCurves( ...
        0,A(1,:),B(1,:),NumTrain,NumTest);

    'Nonvector integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        ones(2),A,B,NumTrain,NumTest);

    'Repeated integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        [0;0.5;0.5],A,B,NumTrain,NumTest);

    'Decreasing integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        [1;0.5;0],A,B,NumTrain,NumTest);

    'Unsorted integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        [0;1;0.5],A,B,NumTrain,NumTest);

    'NaN integration coordinate', ...
    @() GSPTB_CompareCurves( ...
        [0;NaN;1],A,B,NumTrain,NumTest);

    'Infinite integration coordinate', ...
    @() GSPTB_CompareCurves( ...
        [0;0.5;Inf],A,B,NumTrain,NumTest);

    'Complex integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        [0;0.5+1i;1],A,B,NumTrain,NumTest);

    'Nonnumeric integration coordinates', ...
    @() GSPTB_CompareCurves( ...
        'abc',A,B,NumTrain,NumTest);

    'Overflowing integration range', ...
    @() GSPTB_CompareCurves( ...
        [-realmax;0;realmax],A,B,NumTrain,NumTest);

    'Empty reference curves', ...
    @() GSPTB_CompareCurves( ...
        X,[],B,NumTrain,NumTest);

    'Empty alternative curves', ...
    @() GSPTB_CompareCurves( ...
        X,A,[],NumTrain,NumTest);

    'Unequal curve dimensions', ...
    @() GSPTB_CompareCurves( ...
        X,A,B(:,1),NumTrain,NumTest);

    'Incorrect number of curve rows', ...
    @() GSPTB_CompareCurves( ...
        X,A(1:2,:),B(1:2,:),NumTrain,NumTest);

    'Transposed performance matrices', ...
    @() GSPTB_CompareCurves( ...
        X,A',B',NumTrain,NumTest);

    'Single resampling iteration', ...
    @() GSPTB_CompareCurves( ...
        X,A(:,1),B(:,1),80,20);

    'Three-dimensional reference curves', ...
    @() GSPTB_CompareCurves( ...
        X,cat(3,A,A),B,NumTrain,NumTest);

    'Three-dimensional alternative curves', ...
    @() GSPTB_CompareCurves( ...
        X,A,cat(3,B,B),NumTrain,NumTest);

    'Complex reference curves', ...
    @() GSPTB_CompareCurves( ...
        X,A+1i,B,NumTrain,NumTest);

    'Complex alternative curves', ...
    @() GSPTB_CompareCurves( ...
        X,A,B+1i,NumTrain,NumTest);

    'Integer reference curves', ...
    @() GSPTB_CompareCurves( ...
        X,int32(A),B,NumTrain,NumTest);

    'Logical alternative curves', ...
    @() GSPTB_CompareCurves( ...
        X,A,logical(B),NumTrain,NumTest);

    'Nonnumeric reference curves', ...
    @() GSPTB_CompareCurves( ...
        X,num2cell(A),B,NumTrain,NumTest);

    'NaN reference curve value', ...
    @() GSPTB_CompareCurves( ...
        X,ReplaceFirst(A,NaN),B,NumTrain,NumTest);

    'NaN alternative curve value', ...
    @() GSPTB_CompareCurves( ...
        X,A,ReplaceFirst(B,NaN),NumTrain,NumTest);

    'Infinite reference curve value', ...
    @() GSPTB_CompareCurves( ...
        X,ReplaceFirst(A,Inf),B,NumTrain,NumTest);

    'Infinite alternative curve value', ...
    @() GSPTB_CompareCurves( ...
        X,A,ReplaceFirst(B,-Inf),NumTrain,NumTest);

    'Incorrect training partition count', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,80,NumTest);

    'Incorrect test partition count', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,20);

    'Zero training partition size', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,[0;80],NumTest);

    'Negative test partition size', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,[-1;20]);

    'Noninteger training partition size', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,[80.5;80],NumTest);

    'Nonfinite test partition size', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,[20;Inf]);

    'Zero alpha', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,0);

    'Negative alpha', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,-0.05);

    'Unit alpha', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,1);

    'Alpha above one', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,1.05);

    'NaN alpha', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,NaN);

    'Nonscalar alpha', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,[0.05,0.10]);

    'Complex alpha', ...
    @() GSPTB_CompareCurves( ...
        X,A,B,NumTrain,NumTest,0.05+1i);

    'Overflowing normalized AUC', ...
    @() GSPTB_CompareCurves( ...
        [0;2;4],realmax*ones(3,2),B, ...
        NumTrain,NumTest);

    'Overflowing paired AUC variance', ...
    @() GSPTB_CompareCurves( ...
        X,zeros(3,2), ...
        repmat([-1e200,1e200],3,1), ...
        NumTrain,NumTest)

    };


for i = 1:size(InvalidCases,1)

    AssertRejected( ...
        InvalidCases{i,2},InvalidCases{i,1});


    NumInvalidCases = NumInvalidCases+1;
end


Passed(14) = true;

fprintf('Test 14 passed: invalid input rejection.\n');

fprintf('  Rejected invalid cases: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));



%% 16. Global validation summary

TotalRuntime = toc(ValidationTimer);


fprintf('\n');

fprintf('Global validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);


fprintf('Constant curve comparisons: %d\n', ...
    NumConstantComparisons);

fprintf('Linear curve comparisons: %d\n', ...
    NumLinearComparisons);

fprintf('Nonuniform coordinate comparisons: %d\n', ...
    NumNonuniformComparisons);

fprintf('Delegated configurations: %d\n', ...
    NumDelegatedConfigurations);

fprintf('Delegated AUC comparisons: %d\n', ...
    NumDelegatedComparisons);

fprintf('Delegated statistical field comparisons: %d\n', ...
    NumDelegatedStatFields);

fprintf('Independent AUC comparisons: %d\n', ...
    NumIndependentAUCComparisons);

fprintf('Independent statistical comparisons: %d\n', ...
    NumIndependentStatComparisons);

fprintf('Sign reversal comparisons: %d\n', ...
    NumSignComparisons);

fprintf('Common additive curve comparisons: %d\n', ...
    NumOffsetComparisons);

fprintf('Affine coordinate comparisons: %d\n', ...
    NumCoordinateComparisons);

fprintf('Precision configurations: %d\n', ...
    NumPrecisionConfigurations);

fprintf('Precision comparisons: %d\n', ...
    NumPrecisionComparisons);

fprintf('Precision statistical field comparisons: %d\n', ...
    NumPrecisionStatFields);

fprintf('Metadata and interface checks: %d\n', ...
    NumMetadataComparisons);

fprintf('Degenerate configurations: %d\n', ...
    NumDegenerateComparisons);

fprintf('Paper 3 synthetic configurations: %d\n', ...
    NumHistoricalConfigurations);

fprintf('Historical AUC comparisons: %d\n', ...
    NumHistoricalAUCComparisons);

fprintf('Nominal statistical comparisons: %d\n', ...
    NumNominalStatComparisons);

fprintf('Restricted interval comparisons: %d\n', ...
    NumRestrictedComparisons);

fprintf('Archived partition comparisons: %d\n', ...
    NumArchivedComparisons);

fprintf('Archived outer partitions checked: %d\n',M);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));


fprintf('\n');


fprintf('Maximum constant curve error: %.12g\n', ...
    MaxConstantError);

fprintf('Maximum linear curve error: %.12g\n', ...
    MaxLinearError);

fprintf('Maximum nonuniform coordinate error: %.12g\n', ...
    MaxNonuniformError);

fprintf('Maximum independent AUC error: %.12g\n', ...
    MaxIndependentAUCError);

fprintf('Maximum independent statistical error: %.12g\n', ...
    MaxIndependentStatError);

fprintf('Maximum sign reversal error: %.12g\n', ...
    MaxSignError);

fprintf('Maximum common additive curve error: %.12g\n', ...
    MaxOffsetError);

fprintf('Maximum affine coordinate error: %.12g\n', ...
    MaxCoordinateError);

fprintf('Maximum single-double discrepancy: %.12g\n', ...
    MaxPrecisionError);

fprintf('Maximum historical AUC error: %.12g\n', ...
    MaxHistoricalAUCError);

fprintf('Maximum nominal statistical error: %.12g\n', ...
    MaxNominalStatError);

fprintf('Maximum restricted interval error: %.12g\n', ...
    MaxRestrictedError);

fprintf('Maximum archived partition error: %.12g\n', ...
    MaxArchivedError);


fprintf('\n');


fprintf('Full-cohort nominal correction: %.12g\n', ...
    Nominal.Correction);

fprintf('Full-cohort realized correction: %.12g\n', ...
    Full.Correction);

fprintf('Full-cohort relative SE change: %.8f%%\n', ...
    RelativeSEChange);

fprintf('Subset correction: %.12g\n', ...
    SubsetStats.Correction);


fprintf('\n');


fprintf('Total validation time: %.4f seconds\n', ...
    TotalRuntime);


assert(all(Passed), ...
    'One or more validation tests failed.');


fprintf('\n');

fprintf('All curve comparison tests passed.\n');


clear RNGCleanup;



%% Local functions

function AUC = IndependentAUC(X,Y)
% Independently compute normalized AUC using
% explicit scalar trapezoidal integration.

    X = double(X(:));

    Y = double(Y);


    K = numel(X);

    M = size(Y,2);


    AUC = zeros(M,1);


    IntegrationRange = X(end)-X(1);


    for m = 1:M

        Area = 0;


        for k = 1:K-1

            Width = X(k+1)-X(k);


            Height = (Y(k,m)+Y(k+1,m))/2;


            Area = Area+Width*Height;
        end


        AUC(m) = Area/IntegrationRange;
    end
end



function Stats = IndependentStatistics( ...
    A,B,NumTrain,NumTest,Alpha)
% Independently compute paired corrected resampling
% statistics without calling the production
% statistical functions.

    A = double(A(:));

    B = double(B(:));


    NumTrain = double(NumTrain(:));

    NumTest = double(NumTest(:));


    M = numel(A);


    Differences = zeros(M,1);


    SumA = 0;

    SumB = 0;

    SumDifference = 0;

    SumRatio = 0;


    for m = 1:M

        Differences(m) = B(m)-A(m);


        SumA = SumA+A(m);

        SumB = SumB+B(m);

        SumDifference = SumDifference+Differences(m);


        SumRatio = SumRatio+NumTest(m)/NumTrain(m);
    end


    MeanA = SumA/M;

    MeanB = SumB/M;

    MeanDifference = SumDifference/M;


    SumSquares = 0;


    for m = 1:M

        SumSquares = SumSquares+ ...
            (Differences(m)-MeanDifference)^2;
    end


    VarianceDifference = SumSquares/(M-1);


    StdDifference = sqrt(VarianceDifference);


    Correction = 1/M+SumRatio/M;


    SE = sqrt(Correction*VarianceDifference);


    DF = M-1;


    if VarianceDifference == 0

        if MeanDifference == 0

            T = 0;

            P = 1;

        else

            T = sign(MeanDifference)*Inf;

            P = 0;
        end


        CI = [MeanDifference,MeanDifference];

    else

        T = MeanDifference/SE;


        BetaArgument = DF/(DF+T^2);


        P = betainc(BetaArgument,DF/2,0.5);


        CriticalT = -tinv(Alpha/2,DF);


        CI = MeanDifference+ ...
            [-1,1]*CriticalT*SE;
    end


    Stats = struct();


    Stats.NumSplits = M;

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
end



function NumFields = AssertInheritedFields(Actual,Expected)
% Verify exact reproduction of every field returned
% by the corrected resampled t-test.

    Fields = fieldnames(Expected);


    for i = 1:numel(Fields)

        Field = Fields{i};


        assert(isfield(Actual,Field), ...
            'Missing inherited field: %s.',Field);


        assert(isequaln(Actual.(Field),Expected.(Field)), ...
            'Inherited field differs: %s.',Field);
    end


    NumFields = numel(Fields);
end



function [MaxError,NumValues] = AssertStatFields( ...
    Actual,Expected,Tolerance)
% Compare the numerical statistical output fields.
%
% CorrectionInfo is excluded because the
% independent implementation does not reproduce
% the production diagnostic structure.

    Fields = { ...
        'NumSplits', ...
        'MeanA', ...
        'MeanB', ...
        'MeanDifference', ...
        'StdDifference', ...
        'VarianceDifference', ...
        'Correction', ...
        'SE', ...
        'T', ...
        'DF', ...
        'P', ...
        'CI', ...
        'Alpha'};


    MaxError = 0;

    NumValues = 0;


    for i = 1:numel(Fields)

        Field = Fields{i};


        ActualValues = Actual.(Field);

        ExpectedValues = Expected.(Field);


        Error = AssertClose( ...
            ActualValues(:),ExpectedValues(:),Tolerance);


        MaxError = max(MaxError,Error);


        NumValues = NumValues+numel(ActualValues);
    end
end



function [MaxError,NumValues] = AssertContrastFields( ...
    Actual,Expected,Tolerance)
% Compare contrast-related fields independently of
% the individual mean reference and alternative AUCs.

    Fields = { ...
        'NumSplits', ...
        'MeanDifference', ...
        'StdDifference', ...
        'VarianceDifference', ...
        'Correction', ...
        'SE', ...
        'T', ...
        'DF', ...
        'P', ...
        'CI', ...
        'Alpha'};


    MaxError = 0;

    NumValues = 0;


    for i = 1:numel(Fields)

        Field = Fields{i};


        ActualValues = Actual.(Field);

        ExpectedValues = Expected.(Field);


        Error = AssertClose( ...
            ActualValues(:),ExpectedValues(:),Tolerance);


        MaxError = max(MaxError,Error);


        NumValues = NumValues+numel(ActualValues);
    end
end



function Indices = PartitionIndices(Partition,NumSubjects)
% Convert an archived logical mask or numeric index
% vector to a validated column vector of indices.

    assert(isvector(Partition) && ~isempty(Partition), ...
        'Archived partition must be a nonempty vector.');


    if islogical(Partition)

        assert(numel(Partition) == NumSubjects, ...
            'Logical partition has incorrect length.');


        Indices = find(Partition(:));

    else

        validateattributes(Partition,{'numeric'}, ...
            {'real','finite','integer','positive','vector'});


        Indices = double(Partition(:));


        assert(all(Indices <= NumSubjects), ...
            'Archived participant index exceeds cohort size.');
    end


    assert(numel(unique(Indices)) == numel(Indices), ...
        'Archived partition contains duplicate participants.');
end



function Output = ReplaceFirst(Input,Value)
% Replace one array element for invalid-input tests.

    Output = Input;

    Output(1) = Value;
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
        'Invalid input was not rejected: %s.',Description);
end