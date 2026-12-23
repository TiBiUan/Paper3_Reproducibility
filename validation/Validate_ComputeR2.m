% Validate_ComputeR2
%
% Description:
%   Validates the coefficient of determination computation
%   against independent mathematical identities and the
%   original implementation used in Paper 3.
%
%   Empirical validation uses behavioral scores from all
%   archived outer test sets and inner validation folds.
%
% Notes:
%   - No imaging data are loaded.
%   - Empirical prediction vectors are constructed for
%     validation purposes and are not fitted KRR predictions.
%   - Exact agreement with the original implementation is
%     required for nonconstant double-precision vectors.
%   - Constant observed vectors are treated separately,
%     reflecting the revised undefined-R2 convention.
%
% Dependencies:
%   GSPTB_ComputeR2
%   GSPTB_ComputeR2_Original



%% 1. Initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RunEmpirical = true;

Timer = tic;

rng(42,'twister');

TestsPassed = 0;

NumTests = 9;

Tol = 1e-12;

% Synthetic observed values.
y = [-3;-1;0;2;5];

N = numel(y);



%% 2. Test 1: Perfect and mean predictions

% Perfect prediction must yield R2 = 1.
R2 = GSPTB_ComputeR2(y,y);

assert(R2 == 1, ...
    'Perfect prediction did not yield R2 = 1.');

% Prediction of the observed mean must yield R2 = 0.
y_mean = repmat(mean(y),N,1);

R2 = GSPTB_ComputeR2(y_mean,y);

assert(R2 == 0, ...
    'Mean prediction did not yield R2 = 0.');

TestsPassed = TestsPassed+1;

fprintf('Test 1: Perfect and mean predictions -- PASS\n');



%% 3. Test 2: Negative R2 and correlation distinction

% A reflected prediction has perfect squared correlation
% with the observations but poor predictive performance.
y_reflected = 2*mean(y)-y;

R2 = GSPTB_ComputeR2(y_reflected,y);

assert(abs(R2+3) < Tol, ...
    'Incorrect R2 for reflected predictions.');

% A constant prediction offset must reduce R2.
Offset = 4;

y_offset = y+Offset;

Expected = 1-N*Offset^2/sum((y-mean(y)).^2);

R2 = GSPTB_ComputeR2(y_offset,y);

assert(abs(R2-Expected) < Tol, ...
    'Incorrect R2 for offset predictions.');

TestsPassed = TestsPassed+1;

fprintf('Test 2: Negative R2 and correlation distinction -- PASS\n');



%% 4. Test 3: Independent mathematical formulation

y_actual = randn(100,1);

y_fit = y_actual+0.5*randn(100,1);

% Independent norm-based formulation.
Expected = 1-(norm(y_fit-y_actual)/ ...
    norm(y_actual-mean(y_actual)))^2;

R2 = GSPTB_ComputeR2(y_fit,y_actual);

IdentityError = abs(R2-Expected);

assert(IdentityError < Tol, ...
    'Norm-based R2 identity failed.');

TestsPassed = TestsPassed+1;

fprintf('Test 3: Independent mathematical formulation -- PASS\n');



%% 5. Test 4: Translation and scaling invariance

Reference = GSPTB_ComputeR2(y_fit,y_actual);

Offsets = [-10,0,10];

Scales = [-3,0.1,1,5];

InvarianceError = 0;

for a = 1:numel(Offsets)

    for b = 1:numel(Scales)

        Shift = Offsets(a);

        Scale = Scales(b);

        TransformedFit = Scale*y_fit+Shift;

        TransformedActual = Scale*y_actual+Shift;

        R2 = GSPTB_ComputeR2( ...
            TransformedFit,TransformedActual);

        Error = abs(R2-Reference);

        InvarianceError = max(InvarianceError,Error);

        assert(Error < Tol, ...
            'Common translation or scaling invariance failed.');
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 4: Translation and scaling invariance -- PASS\n');



%% 6. Test 5: Vector orientation and numerical precision

Reference = GSPTB_ComputeR2_Original(y_fit,y_actual);

PrecisionError = 0;

OrientationConfigurations = 0;

PrecisionConfigurations = 0;

% Verify all row and column orientation combinations.
FitVectors = {y_fit,y_fit'};

ActualVectors = {y_actual,y_actual'};

for a = 1:2

    for b = 1:2

        R2 = GSPTB_ComputeR2( ...
            FitVectors{a},ActualVectors{b});

        assert(isequal(R2,Reference), ...
            'Vector orientation affected the result.');

        OrientationConfigurations = ...
            OrientationConfigurations+1;
    end
end

% Verify all single and double precision combinations.
FitVectors = {double(y_fit),single(y_fit)};

ActualVectors = {double(y_actual),single(y_actual)};

for a = 1:2

    for b = 1:2

        Fit = FitVectors{a};

        Actual = ActualVectors{b};

        Expected = GSPTB_ComputeR2_Original( ...
            double(Fit),double(Actual));

        R2 = GSPTB_ComputeR2(Fit,Actual);

        assert(isa(R2,'double'), ...
            'R2 was not returned in double precision.');

        assert(isequal(R2,Expected), ...
            'Double-precision computation convention failed.');

        PrecisionError = max(PrecisionError, ...
            abs(R2-Expected));

        PrecisionConfigurations = ...
            PrecisionConfigurations+1;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 5: Orientation and numerical precision -- PASS\n');



%% 7. Test 6: Constant and small-variance observations

% Constant observed vectors must yield NaN for both
% perfect and imperfect predictions.
Constants = [0,1,0.1,-5];

for i = 1:numel(Constants)

    Actual = repmat(Constants(i),100,1);

    R2 = GSPTB_ComputeR2(Actual,Actual);

    assert(isnan(R2), ...
        'Constant observations did not yield NaN.');

    R2 = GSPTB_ComputeR2(Actual+1,Actual);

    assert(isnan(R2), ...
        'Constant observations did not yield NaN.');
end

% Small but nonzero variance must not be discarded.
Actual = 1e-20*[-2;-1;0;1;2];

Fit = 0.5*Actual;

R2 = GSPTB_ComputeR2(Fit,Actual);

assert(abs(R2-0.75) < Tol, ...
    'Small nonzero variance was handled incorrectly.');

% The minimum supported sample size is two.
R2 = GSPTB_ComputeR2([1;2],[1;2]);

assert(R2 == 1, ...
    'Two-observation prediction was handled incorrectly.');

TestsPassed = TestsPassed+1;

fprintf('Test 6: Constant and small-variance observations -- PASS\n');



%% 8. Test 7: Invalid inputs

InvalidCalls = { ...
    @() GSPTB_ComputeR2([],[]), ...
    @() GSPTB_ComputeR2(1,1), ...
    @() GSPTB_ComputeR2([1;2],[1;2;3]), ...
    @() GSPTB_ComputeR2(ones(2),ones(2)), ...
    @() GSPTB_ComputeR2([1;NaN],[1;2]), ...
    @() GSPTB_ComputeR2([1;2],[1;NaN]), ...
    @() GSPTB_ComputeR2([1;Inf],[1;2]), ...
    @() GSPTB_ComputeR2([1;2],[1;Inf]), ...
    @() GSPTB_ComputeR2([1;2+1i],[1;2]), ...
    @() GSPTB_ComputeR2([1;2],[1;2+1i]), ...
    @() GSPTB_ComputeR2('ab',[1;2]), ...
    @() GSPTB_ComputeR2([1;2],{1,2}), ...
    @() GSPTB_ComputeR2(int32([1;2]),[1;2])};

for i = 1:numel(InvalidCalls)

    MustFail(InvalidCalls{i});
end

NumInvalid = numel(InvalidCalls);

TestsPassed = TestsPassed+1;

fprintf('Test 7: Invalid inputs -- PASS\n');



%% 9. Test 8: Original implementation agreement

SyntheticConfigurations = 0;

SyntheticMaxError = 0;

SampleSizes = [2,5,10,100,875];

NumRealizations = 20;

for n = 1:numel(SampleSizes)

    for r = 1:NumRealizations

        Actual = randn(SampleSizes(n),1);

        Fit = randn(SampleSizes(n),1);

        Expected = GSPTB_ComputeR2_Original(Fit,Actual);

        R2 = GSPTB_ComputeR2(Fit,Actual);

        assert(isequal(R2,Expected), ...
            'Synthetic original implementation mismatch.');

        SyntheticMaxError = max(SyntheticMaxError, ...
            abs(R2-Expected));

        SyntheticConfigurations = ...
            SyntheticConfigurations+1;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 8: Original implementation agreement -- PASS\n');



%% 10. Test 9: Empirical validation

if RunEmpirical

    fprintf('\nEmpirical R2 validation\n');

    % Load the archived prediction partitions.
    Loaded = load(fullfile(Root, ...
        'Paper3_PredictionSplits.mat'),'PredSplits');

    Splits = Loaded.PredSplits;

    % Load the behavioral factor scores.
    Cfg = GSPTB_Paper3Config();

    Behavior = load(fullfile(Root,'Factor_Scores.mat'), ...
        'Factor_Scores');

    Names = Cfg.Behavior.Names;

    NumTargets = numel(Names);

    NumSubjects = 875;

    B = double(Behavior.Factor_Scores);

    % Verify behavioral score dimensions and validity.
    assert(isequal(size(B),[NumSubjects,NumTargets]), ...
        'Unexpected behavioral score dimensions.');

    assert(all(isfinite(B(:))), ...
        'Behavioral targets contain nonfinite values.');

    % Initialize empirical validation counters.
    NumOuter = numel(Splits.leftout);

    NumInner = numel(Splits.test{1});

    OuterConfigurations = 0;

    InnerConfigurations = 0;

    NumComparisons = 0;

    ExactMatches = 0;

    EmpiricalMaxError = 0;

    ConstantConfigurations = 0;

    for no = 1:NumOuter

        % Evaluate the outer test participant set.
        Indices = Splits.leftout{no};

        for t = 1:NumTargets

            Actual = B(Indices,t);

            [Count,Matches,Error,IsConstant] = ...
                ComparePredictions(Actual);

            NumComparisons = NumComparisons+Count;

            ExactMatches = ExactMatches+Matches;

            EmpiricalMaxError = max( ...
                EmpiricalMaxError,Error);

            ConstantConfigurations = ...
                ConstantConfigurations+IsConstant;

            OuterConfigurations = ...
                OuterConfigurations+1;
        end

        % Evaluate each inner validation participant set.
        for ni = 1:NumInner

            Indices = Splits.test{no}{ni};

            for t = 1:NumTargets

                Actual = B(Indices,t);

                [Count,Matches,Error,IsConstant] = ...
                    ComparePredictions(Actual);

                NumComparisons = NumComparisons+Count;

                ExactMatches = ExactMatches+Matches;

                EmpiricalMaxError = max( ...
                    EmpiricalMaxError,Error);

                ConstantConfigurations = ...
                    ConstantConfigurations+IsConstant;

                InnerConfigurations = ...
                    InnerConfigurations+1;
            end
        end
    end

    % All nonconstant comparisons must match exactly.
    assert(ExactMatches == NumComparisons, ...
        'Empirical original implementation mismatch.');

    fprintf('Participants: %d\n',NumSubjects);

    fprintf('Behavioral targets: %d\n',NumTargets);

    fprintf('Outer configurations: %d\n', ...
        OuterConfigurations);

    fprintf('Inner configurations: %d\n', ...
        InnerConfigurations);

    fprintf('Total empirical configurations: %d\n', ...
        OuterConfigurations+InnerConfigurations);

    fprintf('Constant observed configurations: %d\n', ...
        ConstantConfigurations);

    fprintf('Exact original matches: %d/%d\n', ...
        ExactMatches,NumComparisons);

    fprintf('Empirical original maximum error: %.9g\n', ...
        EmpiricalMaxError);

    TestsPassed = TestsPassed+1;

    fprintf('Test 9: Empirical validation -- PASS\n');

else

    NumTests = NumTests-1;

    fprintf('Test 9: Empirical validation -- SKIPPED\n');
end



%% 11. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Independent R2 identity error: %.9g\n', ...
    IdentityError);

fprintf('Translation and scaling maximum error: %.9g\n', ...
    InvarianceError);

fprintf('Orientation configurations: %d\n', ...
    OrientationConfigurations);

fprintf('Precision configurations: %d\n', ...
    PrecisionConfigurations);

fprintf('Precision convention maximum error: %.9g\n', ...
    PrecisionError);

fprintf('Invalid configurations rejected: %d\n', ...
    NumInvalid);

fprintf('Synthetic original configurations: %d\n', ...
    SyntheticConfigurations);

fprintf('Synthetic original maximum error: %.9g\n', ...
    SyntheticMaxError);

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



function [Count,Matches,MaxError,IsConstant] = ...
    ComparePredictions(Actual)
% ComparePredictions - Compare revised and original R2
% computations using representative prediction vectors.
%
% Notes:
%   Five prediction configurations are considered:
%       1. Perfect predictions.
%       2. Mean predictions.
%       3. Noisy predictions.
%       4. Shifted predictions.
%       5. Scaled predictions.
%
%   Constant observed vectors are checked separately
%   because the revised implementation intentionally
%   defines their R2 as NaN.

    Actual = double(Actual(:));

    Count = 0;

    Matches = 0;

    MaxError = 0;

    IsConstant = all(Actual == Actual(1));

    Predictions = { ...
        Actual, ...
        repmat(mean(Actual),numel(Actual),1), ...
        Actual+0.5*randn(size(Actual)), ...
        Actual+1, ...
        0.5*Actual};

    for p = 1:numel(Predictions)

        Fit = Predictions{p};

        R2 = GSPTB_ComputeR2(Fit,Actual);

        if IsConstant

            assert(isnan(R2), ...
                'Constant empirical observations did not yield NaN.');

        else

            Expected = GSPTB_ComputeR2_Original(Fit,Actual);

            assert(isequal(R2,Expected), ...
                'Empirical R2 differs from the original.');

            Count = Count+1;

            Matches = Matches+1;

            MaxError = max(MaxError,abs(R2-Expected));
        end
    end
end



function MustFail(Fun)
% MustFail - Verify that an invalid function call raises
% an error.

    Failed = false;

    try

        Fun();

    catch

        Failed = true;
    end

    assert(Failed,'An invalid configuration was accepted.');
end