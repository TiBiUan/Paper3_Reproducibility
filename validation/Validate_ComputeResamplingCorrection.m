% Validate_ComputeResamplingCorrection
%
% Validate GSPTB_ComputeResamplingCorrection using
% analytical solutions, independent scalar computations,
% synthetic partitions, and the archived family-aware
% Paper 3 prediction partitions.
%
% DEPENDENCIES
%
%   GSPTB_ComputeResamplingCorrection
%
%   Inputs/Paper3_PredictionSplits.mat
%
%   Base MATLAB.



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


NumTests = 12;

Passed = false(NumTests,1);


MaxAnalyticalError = 0;

MaxIndependentError = 0;

MaxOrderingError = 0;

MaxScalingError = 0;

MaxDiagnosticError = 0;

MaxSEError = 0;


NumIndependentComparisons = 0;

NumOrderingComparisons = 0;

NumScalingComparisons = 0;

NumInvalidCases = 0;


fprintf('Resampling correction validation\n');

fprintf('================================\n\n');



%% 2. Test 1: Constant-size partitions

NumTrain = repmat(700,100,1);

NumTest = repmat(175,100,1);


Expected = 1/100 + 175/700;


Correction = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);


Error = AssertClose(Correction,Expected,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


assert(isa(Correction,'double'), ...
    'Correction must be double precision.');

assert(isscalar(Correction), ...
    'Correction must be scalar.');


% Minimal valid number of resampling iterations.

CorrectionTwo = GSPTB_ComputeResamplingCorrection( ...
    [80;80],[20;20]);


ExpectedTwo = 1/2 + 20/80;


Error = AssertClose( ...
    CorrectionTwo,ExpectedTwo,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


Passed(1) = true;

fprintf('Test 1 passed: constant-size partitions.\n');



%% 3. Test 2: Variable partition sizes

NumTrain = [80;81;82;83];

NumTest = [20;19;18;17];


Expected = 1/4 + ...
    (20/80 + 19/81 + 18/82 + 17/83)/4;


Correction = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);


Error = AssertClose(Correction,Expected,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


% Verify that the mean of individual ratios is used,
% rather than the ratio of mean sample sizes.

RatioOfMeans = 1/4 + mean(NumTest)/mean(NumTrain);


assert(abs(Correction-RatioOfMeans) > Tolerance, ...
    'Mean of ratios was replaced by ratio of means.');


% Variable total sample sizes are also supported.

NumTrain = [80;100;120;150];

NumTest = [20;30;40;50];


Expected = 1/4 + ...
    (20/80 + 30/100 + 40/120 + 50/150)/4;


Correction = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);


Error = AssertClose(Correction,Expected,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


Passed(2) = true;

fprintf('Test 2 passed: variable partition sizes.\n');



%% 4. Test 3: Independent scalar computation

NumSplitValues = [2,3,5,10,25,50,100,200];

NumRealizations = 20;


for M = NumSplitValues
    for r = 1:NumRealizations

        NumTrain = randi([20,1000],M,1);

        NumTest = randi([5,300],M,1);


        Expected = IndependentCorrection( ...
            NumTrain,NumTest);


        Correction = GSPTB_ComputeResamplingCorrection( ...
            NumTrain,NumTest);


        Error = AssertClose( ...
            Correction,Expected,Tolerance);

        MaxIndependentError = ...
            max(MaxIndependentError,Error);


        NumIndependentComparisons = ...
            NumIndependentComparisons+1;
    end
end


Passed(3) = true;

fprintf('Test 3 passed: independent computation.\n');

fprintf('  Independent comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxIndependentError);



%% 5. Test 4: Vector orientation

NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


[C1,I1] = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);

[C2,I2] = GSPTB_ComputeResamplingCorrection( ...
    NumTrain',NumTest);

[C3,I3] = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest');

[C4,I4] = GSPTB_ComputeResamplingCorrection( ...
    NumTrain',NumTest');


assert(isequal(C1,C2,C3,C4), ...
    'Correction depends on vector orientation.');

assert(isequaln(I1,I2,I3,I4), ...
    'Diagnostics depend on vector orientation.');


assert(iscolumn(I1.NumTrain), ...
    'Training sizes must be a column vector.');

assert(iscolumn(I1.NumTest), ...
    'Test sizes must be a column vector.');

assert(iscolumn(I1.TestTrainRatios), ...
    'Test-to-training ratios must be a column vector.');


Passed(4) = true;

fprintf('Test 4 passed: vector orientation.\n');



%% 6. Test 5: Numerical input types

NumTrain = [80;81;82;83];

NumTest = [20;19;18;17];


[Reference,ReferenceInfo] = ...
    GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest);


NumericTypes = { ...
    'double', ...
    'single', ...
    'uint8', ...
    'uint16', ...
    'uint32', ...
    'uint64', ...
    'int8', ...
    'int16', ...
    'int32', ...
    'int64'};


NumTypeComparisons = 0;


% Test all combinations of supported numeric classes.

for i = 1:numel(NumericTypes)
    for j = 1:numel(NumericTypes)

        TrainTyped = cast(NumTrain,NumericTypes{i});

        TestTyped = cast(NumTest,NumericTypes{j});


        [Correction,Info] = ...
            GSPTB_ComputeResamplingCorrection( ...
                TrainTyped,TestTyped);


        assert(isa(Correction,'double'), ...
            'Correction must be double precision.');

        assert(isequal(Correction,Reference), ...
            'Correction differs across numeric classes.');

        assert(isequaln(Info,ReferenceInfo), ...
            'Diagnostics differ across numeric classes.');


        NumTypeComparisons = NumTypeComparisons+1;
    end
end


Passed(5) = true;

fprintf('Test 5 passed: numerical input types.\n');

fprintf('  Numeric class combinations: %d\n', ...
    NumTypeComparisons);



%% 7. Test 6: Resampling iteration ordering

M = 100;


NumTrain = randi([600,750],M,1);

NumTest = 875-NumTrain;


Reference = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);


NumPermutations = 100;


for r = 1:NumPermutations

    Order = randperm(M);


    [Correction,Info] = ...
        GSPTB_ComputeResamplingCorrection( ...
            NumTrain(Order),NumTest(Order));


    Error = AssertClose( ...
        Correction,Reference,Tolerance);

    MaxOrderingError = max(MaxOrderingError,Error);


    ExpectedRatios = NumTest(Order)./NumTrain(Order);

    ExpectedRatios = ExpectedRatios(:);


    assert(isequal(Info.TestTrainRatios,ExpectedRatios), ...
        'Diagnostic ratios do not preserve input order.');


    NumOrderingComparisons = NumOrderingComparisons+1;
end


Passed(6) = true;

fprintf('Test 6 passed: resampling iteration ordering.\n');

fprintf('  Permutations: %d\n',NumOrderingComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxOrderingError);



%% 8. Test 7: Proportional sample size scaling

M = 100;


NumTrain = randi([600,750],M,1);

NumTest = 875-NumTrain;


Reference = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);


% Common scaling across all resampling iterations.

ScaleFactors = [1,2,3,5,10,100,1000];


for Scale = ScaleFactors

    Correction = GSPTB_ComputeResamplingCorrection( ...
        Scale*NumTrain,Scale*NumTest);


    Error = AssertClose( ...
        Correction,Reference,Tolerance);

    MaxScalingError = max(MaxScalingError,Error);


    NumScalingComparisons = NumScalingComparisons+1;
end


% Distinct proportional scaling for each iteration.

NumRealizations = 20;


for r = 1:NumRealizations

    Scale = randi([1,100],M,1);


    Correction = GSPTB_ComputeResamplingCorrection( ...
        Scale.*NumTrain,Scale.*NumTest);


    Error = AssertClose( ...
        Correction,Reference,Tolerance);

    MaxScalingError = max(MaxScalingError,Error);


    NumScalingComparisons = NumScalingComparisons+1;
end


Passed(7) = true;

fprintf('Test 7 passed: proportional scaling.\n');

fprintf('  Scaling comparisons: %d\n', ...
    NumScalingComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxScalingError);



%% 9. Test 8: Diagnostic field correctness

NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


[Correction,Info] = ...
    GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest);


ExpectedFields = { ...
    'NumSplits'; ...
    'NumTrain'; ...
    'NumTest'; ...
    'TestTrainRatios'; ...
    'MeanTestTrainRatio'; ...
    'MinTestTrainRatio'; ...
    'MaxTestTrainRatio'; ...
    'IndependentCorrection'; ...
    'Correction'; ...
    'SEMultiplier'; ...
    'SEInflationFactor'};


assert(isstruct(Info) && isscalar(Info), ...
    'Diagnostics must be a scalar structure.');

assert(isequal(sort(fieldnames(Info)), ...
    sort(ExpectedFields)), ...
    'Unexpected diagnostic fields.');


ExpectedRatios = [ ...
    175/700; ...
    174/701; ...
    173/702; ...
    172/703];


ExpectedMean = sum(ExpectedRatios)/4;

ExpectedCorrection = 1/4+ExpectedMean;


ExpectedInfo = struct();


ExpectedInfo.NumSplits = 4;

ExpectedInfo.NumTrain = NumTrain;

ExpectedInfo.NumTest = NumTest;

ExpectedInfo.TestTrainRatios = ExpectedRatios;

ExpectedInfo.MeanTestTrainRatio = ExpectedMean;

ExpectedInfo.MinTestTrainRatio = 172/703;

ExpectedInfo.MaxTestTrainRatio = 175/700;

ExpectedInfo.IndependentCorrection = 1/4;

ExpectedInfo.Correction = ExpectedCorrection;

ExpectedInfo.SEMultiplier = sqrt(ExpectedCorrection);

ExpectedInfo.SEInflationFactor = ...
    sqrt(4*ExpectedCorrection);


NumDiagnosticFields = numel(ExpectedFields);


for i = 1:NumDiagnosticFields

    Field = ExpectedFields{i};


    assert(isa(Info.(Field),'double'), ...
        'Unexpected diagnostic precision: %s.',Field);


    Error = AssertClose( ...
        Info.(Field),ExpectedInfo.(Field),Tolerance);

    MaxDiagnosticError = max(MaxDiagnosticError,Error);
end


assert(isequal(Correction,Info.Correction), ...
    'Primary and diagnostic correction values differ.');


% Verify consistency when requesting one output only.

CorrectionOnly = GSPTB_ComputeResamplingCorrection( ...
    NumTrain,NumTest);


assert(isequal(CorrectionOnly,Correction), ...
    'Correction depends on the number of outputs.');


Passed(8) = true;

fprintf('Test 8 passed: diagnostic fields.\n');

fprintf('  Diagnostic fields checked: %d\n', ...
    NumDiagnosticFields);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxDiagnosticError);



%% 10. Test 9: Standard error inflation

NumSplitValues = [2,5,10,25,50,100];

NumRealizations = 20;


NumSEComparisons = 0;


for M = NumSplitValues
    for r = 1:NumRealizations

        NumTrain = randi([600,750],M,1);

        NumTest = 875-NumTrain;


        [Correction,Info] = ...
            GSPTB_ComputeResamplingCorrection( ...
                NumTrain,NumTest);


        Differences = randn(M,1);


        % Sample variance with M-1 normalization.

        Variance = var(Differences,0);


        assert(Variance > 0, ...
            'Unexpected zero synthetic variance.');


        % Standard error assuming independence.

        SEIndependent = std(Differences,0)/sqrt(M);


        % Corrected standard error.

        SECorrected = sqrt(Correction*Variance);


        % Independent expression using the ratio of
        % corrected to uncorrected variance.

        ExpectedInflation = sqrt( ...
            1 + M*mean(NumTest./NumTrain));


        ActualInflation = SECorrected/SEIndependent;


        Error = AssertClose( ...
            ActualInflation,ExpectedInflation,Tolerance);

        MaxSEError = max(MaxSEError,Error);


        Error = AssertClose( ...
            Info.SEInflationFactor, ...
            ActualInflation,Tolerance);

        MaxSEError = max(MaxSEError,Error);


        Error = AssertClose( ...
            Info.SEMultiplier*sqrt(Variance), ...
            SECorrected,Tolerance);

        MaxSEError = max(MaxSEError,Error);


        assert(SECorrected > SEIndependent, ...
            'Corrected standard error must be larger.');


        NumSEComparisons = NumSEComparisons+3;
    end
end


Passed(9) = true;

fprintf('Test 9 passed: standard error inflation.\n');

fprintf('  Scalar comparisons: %d\n',NumSEComparisons);

fprintf('  Maximum absolute error: %.12g\n',MaxSEError);



%% 11. Test 10: Reduced-cohort Paper 3 partitions

% Standard reduced-cohort integration validation:
%
%   60 participants.
%   5 outer splits.
%   48 training participants.
%   12 test participants.

NumTrain = repmat(48,5,1);

NumTest = repmat(12,5,1);


[ReducedCorrection,ReducedInfo] = ...
    GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest);


Expected = 1/5 + 12/48;


Error = AssertClose( ...
    ReducedCorrection,Expected,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


assert(ReducedInfo.NumSplits == 5, ...
    'Unexpected reduced-cohort split count.');


assert(all(ReducedInfo.TestTrainRatios == 0.25), ...
    'Unexpected reduced-cohort partition ratios.');


Passed(10) = true;

fprintf('Test 10 passed: reduced-cohort partitions.\n');

fprintf('  Correction: %.12g\n',ReducedCorrection);

fprintf('  SE multiplier: %.12g\n', ...
    ReducedInfo.SEMultiplier);



%% 12. Test 11: Archived Paper 3 partitions


%% 12.1. Load archived partitions

PartitionFile = fullfile( ...
    Root,'Paper3_PredictionSplits.mat');


assert(isfile(PartitionFile), ...
    'Prediction partition archive not found: %s', ...
    PartitionFile);


Loaded = load(PartitionFile,'PredSplits');


assert(isfield(Loaded,'PredSplits'), ...
    'Archive does not contain PredSplits.');


PredSplits = Loaded.PredSplits;


assert(isstruct(PredSplits) && isscalar(PredSplits), ...
    'PredSplits must be a scalar structure.');

assert(isfield(PredSplits,'tt') && ...
    isfield(PredSplits,'leftout'), ...
    'Missing outer partition fields.');


assert(iscell(PredSplits.tt) && ...
    iscell(PredSplits.leftout), ...
    'Outer partitions must be stored as cell arrays.');


NumOuter = numel(PredSplits.tt);


assert(NumOuter == 100, ...
    'Unexpected full-cohort outer split count.');

assert(numel(PredSplits.leftout) == NumOuter, ...
    'Training and test split counts differ.');


NumSubjects = 875;


%% 12.2. Recover realized partition sizes

NumTrain = zeros(NumOuter,1);

NumTest = zeros(NumOuter,1);


for no = 1:NumOuter

    Train = PartitionIndices( ...
        PredSplits.tt{no},NumSubjects);

    Test = PartitionIndices( ...
        PredSplits.leftout{no},NumSubjects);


    assert(isempty(intersect(Train,Test)), ...
        'Overlapping training and test sets: split %d.',no);


    assert(isequal(sort([Train;Test]), ...
        (1:NumSubjects)'), ...
        'Incomplete outer partition: split %d.',no);


    NumTrain(no) = numel(Train);

    NumTest(no) = numel(Test);
end


assert(all(NumTrain+NumTest == NumSubjects), ...
    'Unexpected full-cohort partition sizes.');


assert(min(NumTrain) == 700 && max(NumTrain) == 703, ...
    'Unexpected realized training size range.');

assert(min(NumTest) == 172 && max(NumTest) == 175, ...
    'Unexpected realized test size range.');


%% 12.3. Verify the archived size distribution

ExpectedSizes = [ ...
    700,175; ...
    701,174; ...
    702,173; ...
    703,172];


ExpectedCounts = [52;35;9;4];


ActualCounts = zeros(size(ExpectedCounts));


for i = 1:size(ExpectedSizes,1)

    ActualCounts(i) = nnz( ...
        NumTrain == ExpectedSizes(i,1) & ...
        NumTest == ExpectedSizes(i,2));
end


assert(isequal(ActualCounts,ExpectedCounts), ...
    'Archived partition size distribution differs.');


%% 12.4. Compute the realized correction

[EmpiricalCorrection,EmpiricalInfo] = ...
    GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest);


Expected = IndependentCorrection(NumTrain,NumTest);


Error = AssertClose( ...
    EmpiricalCorrection,Expected,Tolerance);

MaxIndependentError = max(MaxIndependentError,Error);


NumIndependentComparisons = ...
    NumIndependentComparisons+1;


% Independently recover the correction from the
% previously established partition size distribution.

ExpectedRatios = ExpectedSizes(:,2)./ ...
    ExpectedSizes(:,1);


ExpectedMeanRatio = ...
    sum(ExpectedCounts.*ExpectedRatios)/NumOuter;


ExpectedCorrection = 1/NumOuter+ExpectedMeanRatio;


Error = AssertClose( ...
    EmpiricalCorrection,ExpectedCorrection,Tolerance);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


%% 12.5. Compare with the nominal correction

NominalRatio = 0.25;


NominalCorrection = 1/NumOuter+NominalRatio;


NominalSEMultiplier = sqrt(NominalCorrection);


DeltaCorrection = EmpiricalCorrection-NominalCorrection;


RelativeCorrectionChange = ...
    100*(EmpiricalCorrection/NominalCorrection-1);


RelativeSEChange = ...
    100*(EmpiricalInfo.SEMultiplier/ ...
    NominalSEMultiplier-1);


assert(EmpiricalCorrection < NominalCorrection, ...
    'Unexpected realized correction relative to nominal.');


%% 12.6. Report empirical partition diagnostics

fprintf('  Archived participants: %d\n',NumSubjects);

fprintf('  Archived outer splits: %d\n',NumOuter);


fprintf('  Training size range: %d-%d\n', ...
    min(NumTrain),max(NumTrain));

fprintf('  Mean training size: %.12g\n',mean(NumTrain));


fprintf('  Test size range: %d-%d\n', ...
    min(NumTest),max(NumTest));

fprintf('  Mean test size: %.12g\n',mean(NumTest));


fprintf('\n');

fprintf('  Realized partition size distribution:\n');


for i = 1:size(ExpectedSizes,1)

    fprintf('    %d train / %d test: %d splits\n', ...
        ExpectedSizes(i,1),ExpectedSizes(i,2), ...
        ActualCounts(i));
end


fprintf('\n');


fprintf('  Minimum test/train ratio: %.12g\n', ...
    EmpiricalInfo.MinTestTrainRatio);

fprintf('  Maximum test/train ratio: %.12g\n', ...
    EmpiricalInfo.MaxTestTrainRatio);

fprintf('  Mean test/train ratio: %.12g\n', ...
    EmpiricalInfo.MeanTestTrainRatio);


fprintf('\n');


fprintf('  Nominal correction: %.12g\n', ...
    NominalCorrection);

fprintf('  Realized correction: %.12g\n', ...
    EmpiricalCorrection);

fprintf('  Absolute correction change: %.12g\n', ...
    DeltaCorrection);

fprintf('  Relative correction change: %.8f%%\n', ...
    RelativeCorrectionChange);


fprintf('\n');


fprintf('  Nominal SE multiplier: %.12g\n', ...
    NominalSEMultiplier);

fprintf('  Realized SE multiplier: %.12g\n', ...
    EmpiricalInfo.SEMultiplier);

fprintf('  Relative SE change: %.8f%%\n', ...
    RelativeSEChange);

fprintf('  Realized SE inflation factor: %.12g\n', ...
    EmpiricalInfo.SEInflationFactor);


Passed(11) = true;

fprintf('Test 11 passed: archived Paper 3 partitions.\n');



%% 13. Test 12: Invalid input rejection

NumTrain = [700;701;702;703];

NumTest = [175;174;173;172];


InvalidCases = {

    'Missing test sizes', ...
    @() GSPTB_ComputeResamplingCorrection(NumTrain);

    'Too many inputs', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest,1);

    'Empty training sizes', ...
    @() GSPTB_ComputeResamplingCorrection([],NumTest);

    'Empty test sizes', ...
    @() GSPTB_ComputeResamplingCorrection(NumTrain,[]);

    'Single resampling iteration', ...
    @() GSPTB_ComputeResamplingCorrection(700,175);

    'Unequal vector lengths', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest(1:3));

    'Scalar training size without broadcasting', ...
    @() GSPTB_ComputeResamplingCorrection(700,NumTest);

    'Scalar test size without broadcasting', ...
    @() GSPTB_ComputeResamplingCorrection(NumTrain,175);

    'Nonvector training sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        reshape(NumTrain,2,2),NumTest);

    'Nonvector test sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,reshape(NumTest,2,2));

    'Nonnumeric training sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        'abcd',NumTest);

    'Nonnumeric test sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,'abcd');

    'Logical training sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        true(4,1),NumTest);

    'Logical test sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,true(4,1));

    'Complex training sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain+1i,NumTest);

    'Complex test sizes', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest+1i);

    'NaN training size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        [700;NaN;702;703],NumTest);

    'NaN test size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,[175;NaN;173;172]);

    'Infinite training size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        [700;Inf;702;703],NumTest);

    'Infinite test size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,[175;Inf;173;172]);

    'Zero training size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        [700;0;702;703],NumTest);

    'Zero test size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,[175;0;173;172]);

    'Negative training size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        [700;-701;702;703],NumTest);

    'Negative test size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,[175;-174;173;172]);

    'Noninteger training size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        [700;701.5;702;703],NumTest);

    'Noninteger test size', ...
    @() GSPTB_ComputeResamplingCorrection( ...
        NumTrain,[175;174.5;173;172])

    };


for i = 1:size(InvalidCases,1)

    AssertRejected(InvalidCases{i,2}, ...
        InvalidCases{i,1});


    NumInvalidCases = NumInvalidCases+1;
end


Passed(12) = true;

fprintf('Test 12 passed: invalid input rejection.\n');

fprintf('  Rejected invalid cases: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));



%% 14. Global validation summary

TotalRuntime = toc(ValidationTimer);


fprintf('\n');

fprintf('Global validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);


fprintf('Independent correction comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('Numeric class combinations: %d\n', ...
    NumTypeComparisons);

fprintf('Ordering comparisons: %d\n', ...
    NumOrderingComparisons);

fprintf('Scaling comparisons: %d\n', ...
    NumScalingComparisons);

fprintf('Diagnostic fields checked: %d\n', ...
    NumDiagnosticFields);

fprintf('Standard error comparisons: %d\n', ...
    NumSEComparisons);

fprintf('Archived outer partitions checked: %d\n', ...
    NumOuter);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));


fprintf('\n');


fprintf('Maximum analytical error: %.12g\n', ...
    MaxAnalyticalError);

fprintf('Maximum independent error: %.12g\n', ...
    MaxIndependentError);

fprintf('Maximum ordering error: %.12g\n', ...
    MaxOrderingError);

fprintf('Maximum scaling error: %.12g\n', ...
    MaxScalingError);

fprintf('Maximum diagnostic error: %.12g\n', ...
    MaxDiagnosticError);

fprintf('Maximum standard error discrepancy: %.12g\n', ...
    MaxSEError);


fprintf('\n');


fprintf('Reduced-cohort correction: %.12g\n', ...
    ReducedCorrection);

fprintf('Full-cohort mean test/train ratio: %.12g\n', ...
    EmpiricalInfo.MeanTestTrainRatio);

fprintf('Full-cohort nominal correction: %.12g\n', ...
    NominalCorrection);

fprintf('Full-cohort realized correction: %.12g\n', ...
    EmpiricalCorrection);

fprintf('Full-cohort realized SE multiplier: %.12g\n', ...
    EmpiricalInfo.SEMultiplier);

fprintf('Full-cohort relative SE change: %.8f%%\n', ...
    RelativeSEChange);

fprintf('Full-cohort SE inflation factor: %.12g\n', ...
    EmpiricalInfo.SEInflationFactor);


fprintf('\n');

fprintf('Total validation time: %.4f seconds\n', ...
    TotalRuntime);


assert(all(Passed), ...
    'One or more validation tests failed.');


fprintf('\n');

fprintf('All resampling correction tests passed.\n');


clear RNGCleanup;



%% Local functions

function Correction = IndependentCorrection( ...
    NumTrain,NumTest)
% Independently compute the variance multiplier using
% explicit scalar accumulation.

    NumTrain = double(NumTrain(:));

    NumTest = double(NumTest(:));


    M = numel(NumTrain);


    RatioSum = 0;


    for m = 1:M

        RatioSum = RatioSum+NumTest(m)/NumTrain(m);
    end


    Correction = (1+RatioSum)/M;
end



function Indices = PartitionIndices(Selection,NumSubjects)
% Convert a logical partition mask or numeric index
% vector into a validated column vector of indices.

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