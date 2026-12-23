% Validate_HolmCorrection
%
% Validate GSPTB_HolmCorrection using analytical
% solutions, independent scalar computations,
% historical expressions, invariance properties,
% and the original sequential Holm rejection
% procedure.
%
% DEPENDENCIES
%
%   GSPTB_HolmCorrection
%
%   Base MATLAB.



%% 1. Initialization

clear;
clc;


ProjectRoot = fileparts(fileparts(mfilename('fullpath')));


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

MaxHistoricalError = 0;

MaxOrderingError = 0;

MaxPrecisionError = 0;


NumAnalyticalComparisons = 0;

NumIndependentComparisons = 0;

NumHistoricalComparisons = 0;

NumMonotonicityComparisons = 0;

NumBoundComparisons = 0;

NumOrderingComparisons = 0;

NumTieComparisons = 0;

NumBoundaryComparisons = 0;

NumShapeComparisons = 0;

NumPrecisionComparisons = 0;

NumDecisionComparisons = 0;

NumInvalidCases = 0;


fprintf('Holm correction validation\n');

fprintf('==========================\n\n');



%% 2. Test 1: Analytical examples

InputCases = { ...
    [0.030;0.001;0.040;0.010], ...
    [0.01;0.01;0.02;0.02], ...
    [0.001;0.010;0.020;0.100], ...
    [0.40;0.50;0.60;0.70], ...
    [0;0.01;0.05;1], ...
    [0.04;0.01;0.03]};


ExpectedCases = { ...
    [0.060;0.004;0.060;0.030], ...
    [0.040;0.040;0.040;0.040], ...
    [0.004;0.030;0.040;0.100], ...
    [1;1;1;1], ...
    [0;0.03;0.10;1], ...
    [0.06;0.03;0.06]};


for i = 1:numel(InputCases)

    P = InputCases{i};

    Expected = ExpectedCases{i};


    Adjusted = GSPTB_HolmCorrection(P);


    Error = AssertClose( ...
        Adjusted,Expected,Tolerance);

    MaxAnalyticalError = ...
        max(MaxAnalyticalError,Error);


    NumAnalyticalComparisons = ...
        NumAnalyticalComparisons+numel(P);
end


Passed(1) = true;

fprintf('Test 1 passed: analytical examples.\n');

fprintf('  Scalar comparisons: %d\n', ...
    NumAnalyticalComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxAnalyticalError);



%% 3. Test 2: Independent scalar computation

FamilySizes = [1,2,3,5,10,16,28,32,48,100,200];

NumRealizations = 20;


for M = FamilySizes
    for r = 1:NumRealizations

        P = GeneratePValues(M,r);


        Adjusted = GSPTB_HolmCorrection(P);


        Expected = IndependentHolm(P);


        Error = AssertClose( ...
            Adjusted,Expected,Tolerance);

        MaxIndependentError = ...
            max(MaxIndependentError,Error);


        NumIndependentComparisons = ...
            NumIndependentComparisons+M;
    end
end


Passed(2) = true;

fprintf('Test 2 passed: independent computation.\n');

fprintf('  Independent scalar comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxIndependentError);



%% 4. Test 3: Historical-expression compatibility

% Include known Paper 3 comparison family sizes,
% together with additional sizes covering small
% and larger comparison families.
%
% Historical expressions:
%
%   Layer 1, Layers 3-5, Layer 6A:
%       (m-(0:m-1)').*sp
%
%   Layer 2, Layer 7:
%       (m-(1:m)'+1).*sorted

FamilySizes = [1,4,8,16,20,24,28,32,48,96,100];

NumRealizations = 25;


for M = FamilySizes
    for r = 1:NumRealizations

        P = GeneratePValues(M,r);


        Adjusted = GSPTB_HolmCorrection(P);


        HistoricalA = HistoricalHolmA(P);

        HistoricalB = HistoricalHolmB(P);


        assert(isequal(Adjusted,HistoricalA), ...
            'Historical expression A differs.');

        assert(isequal(Adjusted,HistoricalB), ...
            'Historical expression B differs.');


        ErrorA = max(abs(Adjusted-HistoricalA));

        ErrorB = max(abs(Adjusted-HistoricalB));


        MaxHistoricalError = max( ...
            [MaxHistoricalError,ErrorA,ErrorB]);


        NumHistoricalComparisons = ...
            NumHistoricalComparisons+2*M;
    end
end


Passed(3) = true;

fprintf('Test 3 passed: historical expressions.\n');

fprintf('  Exact scalar comparisons: %d\n', ...
    NumHistoricalComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxHistoricalError);



%% 5. Test 4: Sorted monotonicity

FamilySizes = [2,3,5,16,28,32,48,100,200];

NumRealizations = 25;


for M = FamilySizes
    for r = 1:NumRealizations

        P = GeneratePValues(M,r);


        Adjusted = GSPTB_HolmCorrection(P);


        [~,Order] = sort(P,'ascend');


        SortedAdjusted = Adjusted(Order);


        assert(all(diff(SortedAdjusted) >= 0), ...
            'Sorted adjusted p-values are not monotonic.');


        NumMonotonicityComparisons = ...
            NumMonotonicityComparisons+M-1;
    end
end


Passed(4) = true;

fprintf('Test 4 passed: sorted monotonicity.\n');

fprintf('  Adjacent-value comparisons: %d\n', ...
    NumMonotonicityComparisons);



%% 6. Test 5: Probability bounds

% For every hypothesis:
%
%   0 <= PAdjusted <= 1
%
%   P <= PAdjusted
%
%   PAdjusted <= min(1,M*P)

FamilySizes = [1,2,3,5,16,28,32,48,100,200];

NumRealizations = 25;


for M = FamilySizes
    for r = 1:NumRealizations

        P = GeneratePValues(M,r);


        Adjusted = GSPTB_HolmCorrection(P);


        Bonferroni = min(1,M*P);


        assert(all(isfinite(Adjusted)), ...
            'Adjusted p-values must be finite.');

        assert(all(Adjusted >= 0), ...
            'Negative adjusted p-value.');

        assert(all(Adjusted <= 1), ...
            'Adjusted p-value exceeds one.');

        assert(all(Adjusted >= P), ...
            'Adjusted p-value is smaller than raw p-value.');

        assert(all(Adjusted <= Bonferroni), ...
            'Holm adjustment exceeds Bonferroni adjustment.');


        NumBoundComparisons = ...
            NumBoundComparisons+4*M;
    end
end


Passed(5) = true;

fprintf('Test 5 passed: probability bounds.\n');

fprintf('  Scalar inequality comparisons: %d\n', ...
    NumBoundComparisons);



%% 7. Test 6: Hypothesis ordering invariance

FamilySizes = [4,16,28,32,48,100,200];

NumPermutations = 25;


for M = FamilySizes

    % Include tied values to verify that invariance
    % also holds when the sorting order is ambiguous.

    P = round(100*rand(M,1))/100;


    Reference = GSPTB_HolmCorrection(P);


    for r = 1:NumPermutations

        Order = randperm(M);


        Permuted = GSPTB_HolmCorrection(P(Order));


        Restored = zeros(M,1);

        Restored(Order) = Permuted;


        assert(isequal(Restored,Reference), ...
            'Holm correction depends on hypothesis ordering.');


        Error = max(abs(Restored-Reference));


        MaxOrderingError = max(MaxOrderingError,Error);


        NumOrderingComparisons = ...
            NumOrderingComparisons+M;
    end
end


Passed(6) = true;

fprintf('Test 6 passed: hypothesis ordering.\n');

fprintf('  Exact scalar comparisons: %d\n', ...
    NumOrderingComparisons);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxOrderingError);



%% 8. Test 7: Tied p-values

FamilySizes = [4,16,28,32,48,100,200];

NumRealizations = 25;


TieValues = [0;0.001;0.005;0.01;0.02;0.05;0.1;1];


for M = FamilySizes
    for r = 1:NumRealizations

        P = TieValues(randi(numel(TieValues),M,1));


        Adjusted = GSPTB_HolmCorrection(P);


        UniqueP = unique(P);


        for i = 1:numel(UniqueP)

            Selected = P == UniqueP(i);


            if nnz(Selected) > 1

                Values = Adjusted(Selected);


                assert(all(Values == Values(1)), ...
                    'Tied p-values have different adjustments.');


                NumTieComparisons = ...
                    NumTieComparisons+numel(Values)-1;
            end
        end


        Expected = IndependentHolm(P);


        assert(isequal(Adjusted,Expected), ...
            'Tied-value correction differs from reference.');
    end
end


% Explicitly verify completely tied families.

FamilySizes = [2,5,16,28,48,100];

CommonValues = [0,0.001,0.01,0.05,0.5,1];


NumCompleteTieComparisons = 0;


for M = FamilySizes
    for Value = CommonValues

        P = repmat(Value,M,1);


        Adjusted = GSPTB_HolmCorrection(P);


        Expected = repmat(min(1,M*Value),M,1);


        assert(isequal(Adjusted,Expected), ...
            'Completely tied family differs from reference.');


        NumCompleteTieComparisons = ...
            NumCompleteTieComparisons+M;
    end
end


Passed(7) = true;

fprintf('Test 7 passed: tied p-values.\n');

fprintf('  Within-tie comparisons: %d\n', ...
    NumTieComparisons);

fprintf('  Completely tied scalar comparisons: %d\n', ...
    NumCompleteTieComparisons);



%% 9. Test 8: Singleton and boundary probabilities


%% 9.1. Singleton families

SingletonValues = [ ...
    0, ...
    eps(0), ...
    realmin('double'), ...
    1e-300, ...
    1e-100, ...
    1e-20, ...
    eps, ...
    0.001, ...
    0.05, ...
    0.5, ...
    1-eps, ...
    1];


for P = SingletonValues

    Adjusted = GSPTB_HolmCorrection(P);


    assert(isequal(Adjusted,P), ...
        'Singleton p-value was modified.');


    NumBoundaryComparisons = ...
        NumBoundaryComparisons+1;
end


%% 9.2. Families containing only zeros or ones

FamilySizes = [2,5,16,28,32,48,100,200];


for M = FamilySizes

    PZero = zeros(M,1);

    POne = ones(M,1);


    AdjustedZero = GSPTB_HolmCorrection(PZero);

    AdjustedOne = GSPTB_HolmCorrection(POne);


    assert(isequal(AdjustedZero,PZero), ...
        'All-zero family was modified.');

    assert(isequal(AdjustedOne,POne), ...
        'All-one family was modified.');


    NumBoundaryComparisons = ...
        NumBoundaryComparisons+2*M;
end


%% 9.3. Mixed boundary and extreme probabilities

P = [ ...
    0; ...
    eps(0); ...
    realmin('double'); ...
    1e-300; ...
    1e-200; ...
    1e-100; ...
    1e-20; ...
    0.001; ...
    0.05; ...
    0.5; ...
    1-eps; ...
    1];


Adjusted = GSPTB_HolmCorrection(P);


Expected = IndependentHolm(P);


assert(isequal(Adjusted,Expected), ...
    'Extreme-probability adjustment differs.');


assert(all(Adjusted(P == 0) == 0), ...
    'Zero probabilities were modified.');

assert(all(Adjusted(P == 1) == 1), ...
    'Unit probabilities were modified.');

assert(all(Adjusted(P > 0) > 0), ...
    'Positive probabilities were lost.');


NumBoundaryComparisons = ...
    NumBoundaryComparisons+numel(P);


Passed(8) = true;

fprintf('Test 8 passed: singleton and boundary values.\n');

fprintf('  Exact scalar comparisons: %d\n', ...
    NumBoundaryComparisons);



%% 10. Test 9: Multidimensional shape preservation

Shapes = { ...
    [1,48], ...
    [48,1], ...
    [6,8], ...
    [8,6], ...
    [2,3,8], ...
    [4,4,3], ...
    [1,4,12], ...
    [4,1,12], ...
    [2,2,3,4], ...
    [1,2,1,3,8]};


M = 48;


P = GeneratePValues(M,4);


Reference = GSPTB_HolmCorrection(P);


for i = 1:numel(Shapes)

    CurrentShape = Shapes{i};


    Input = reshape(P,CurrentShape);


    Adjusted = GSPTB_HolmCorrection(Input);


    assert(isequal(size(Adjusted),size(Input)), ...
        'Original input dimensions were not preserved.');

    assert(isequal(Adjusted(:),Reference(:)), ...
        'Correction depends on input dimensions.');


    NumShapeComparisons = ...
        NumShapeComparisons+numel(Input);
end


Passed(9) = true;

fprintf('Test 9 passed: multidimensional inputs.\n');

fprintf('  Input shapes: %d\n',numel(Shapes));

fprintf('  Exact scalar comparisons: %d\n', ...
    NumShapeComparisons);



%% 11. Test 10: Numerical precision

FamilySizes = [1,2,16,28,32,48,100,200];

NumRealizations = 25;


for M = FamilySizes
    for r = 1:NumRealizations

        PDouble = GeneratePValues(M,r);

        PSingle = single(PDouble);


        AdjustedDouble = ...
            GSPTB_HolmCorrection(PDouble);

        AdjustedSingle = ...
            GSPTB_HolmCorrection(PSingle);


        ExpectedSingle = ...
            GSPTB_HolmCorrection(double(PSingle));


        assert(isa(AdjustedDouble,'double'), ...
            'Double input must produce double output.');

        assert(isa(AdjustedSingle,'double'), ...
            'Single input must produce double output.');


        assert(isequal(AdjustedSingle,ExpectedSingle), ...
            'Single input differs from explicit conversion.');


        Error = max(abs( ...
            AdjustedDouble-AdjustedSingle));


        MaxPrecisionError = ...
            max(MaxPrecisionError,Error);


        NumPrecisionComparisons = ...
            NumPrecisionComparisons+M;
    end
end


% The difference between single- and double-input
% results reflects input quantization. Allow for
% amplification by the family-size multiplier.

PrecisionTolerance = ...
    max(FamilySizes)*double(eps('single'));


assert(MaxPrecisionError <= PrecisionTolerance, ...
    'Unexpected single-double discrepancy.');


Passed(10) = true;

fprintf('Test 10 passed: numerical precision.\n');

fprintf('  Exact conversion comparisons: %d\n', ...
    NumPrecisionComparisons);

fprintf('  Maximum single-double discrepancy: %.12g\n', ...
    MaxPrecisionError);

fprintf('  Precision tolerance: %.12g\n', ...
    PrecisionTolerance);



%% 12. Test 11: Holm rejection decisions


%% 12.1. Independent sequential rejection

% Independently apply the original Holm step-down
% rejection procedure.
%
% For sorted p-values, reject the current hypothesis
% only if:
%
%   PSorted(i) < Alpha/(M-i+1)
%
% Stop at the first nonrejected hypothesis.
%
% The strict inequality reproduces the historical
% Paper 3 significance convention.

FamilySizes = [1,2,4,8,16,28,32,48,100,200];

AlphaValues = [0.001,0.01,0.025,0.05,0.10,0.20];

NumRealizations = 30;


NumSignificant = 0;

NumNonsignificant = 0;

NumBoundaryExcluded = 0;


for M = FamilySizes
    for r = 1:NumRealizations

        P = GeneratePValues(M,r);


        Adjusted = GSPTB_HolmCorrection(P);


        for Alpha = AlphaValues

            Actual = Adjusted < Alpha;


            Expected = SequentialHolm(P,Alpha);


            % Algebraically equivalent multiplication
            % and division can differ at the numerical
            % significance boundary. Handle these
            % cases separately using exact examples.

            AwayFromBoundary = ...
                abs(Adjusted-Alpha) > Tolerance;


            assert(isequal( ...
                Actual(AwayFromBoundary), ...
                Expected(AwayFromBoundary)), ...
                'Sequential Holm rejection decisions differ.');


            NumDecisionComparisons = ...
                NumDecisionComparisons+ ...
                nnz(AwayFromBoundary);


            NumBoundaryExcluded = ...
                NumBoundaryExcluded+ ...
                nnz(~AwayFromBoundary);


            NumSignificant = NumSignificant+ ...
                nnz(Actual(AwayFromBoundary));


            NumNonsignificant = NumNonsignificant+ ...
                nnz(~Actual(AwayFromBoundary));
        end
    end
end


assert(NumSignificant > 0, ...
    'No significant comparisons were tested.');

assert(NumNonsignificant > 0, ...
    'No nonsignificant comparisons were tested.');


%% 12.2. Exact significance boundaries

% Use binary-exact probabilities and thresholds
% to avoid floating-point ambiguity.

Alpha = 0.125;


% First hypothesis lies exactly at its Holm
% rejection threshold. No hypothesis is rejected.

P = [0.03125;0.0625;0.0625;0.125];


Adjusted = GSPTB_HolmCorrection(P);


assert(Adjusted(1) == Alpha, ...
    'Expected exact significance boundary.');


Actual = Adjusted < Alpha;

Expected = false(4,1);


assert(isequal(Actual,Expected), ...
    'Strict significance criterion was not preserved.');

assert(isequal(Actual,SequentialHolm(P,Alpha)), ...
    'Exact-boundary sequential decisions differ.');


NumExactBoundaryDecisions = numel(P);


% The first hypothesis is significant, but the
% second lies exactly at its Holm threshold.
% All remaining hypotheses must be retained.

P = [0.015625;0.0625;0.125];

Alpha = 0.125;


Adjusted = GSPTB_HolmCorrection(P);


assert(Adjusted(2) == Alpha, ...
    'Expected exact second-hypothesis boundary.');


Actual = Adjusted < Alpha;

Expected = [true;false;false];


assert(isequal(Actual,Expected), ...
    'Incorrect strict step-down decisions.');

assert(isequal(Actual,SequentialHolm(P,Alpha)), ...
    'Exact-boundary sequential decisions differ.');


NumExactBoundaryDecisions = ...
    NumExactBoundaryDecisions+numel(P);


% Verify that values immediately below and above
% a singleton significance threshold are handled
% consistently.

Alpha = 0.125;


P = [Alpha-eps(Alpha),Alpha,Alpha+eps(Alpha)];

Expected = [true,false,false];


for i = 1:numel(P)

    Adjusted = GSPTB_HolmCorrection(P(i));


    assert((Adjusted < Alpha) == Expected(i), ...
        'Incorrect singleton boundary decision.');


    NumExactBoundaryDecisions = ...
        NumExactBoundaryDecisions+1;
end


Passed(11) = true;

fprintf('Test 11 passed: sequential Holm decisions.\n');

fprintf('  Randomized decision comparisons: %d\n', ...
    NumDecisionComparisons);

fprintf('  Significant decisions: %d\n', ...
    NumSignificant);

fprintf('  Nonsignificant decisions: %d\n', ...
    NumNonsignificant);

fprintf('  Near-boundary exclusions: %d\n', ...
    NumBoundaryExcluded);

fprintf('  Exact-boundary decisions: %d\n', ...
    NumExactBoundaryDecisions);



%% 13. Test 12: Invalid input rejection

InvalidCases = {

    'Missing input', ...
    @() GSPTB_HolmCorrection();

    'Too many inputs', ...
    @() GSPTB_HolmCorrection([0.01;0.02],0.05);

    'Empty array', ...
    @() GSPTB_HolmCorrection([]);

    'Empty multidimensional array', ...
    @() GSPTB_HolmCorrection(zeros(2,0,3));

    'Character input', ...
    @() GSPTB_HolmCorrection('abc');

    'String input', ...
    @() GSPTB_HolmCorrection("abc");

    'Cell array input', ...
    @() GSPTB_HolmCorrection({0.01,0.02});

    'Structure input', ...
    @() GSPTB_HolmCorrection(struct('P',0.01));

    'Logical input', ...
    @() GSPTB_HolmCorrection([true;false]);

    'Integer input', ...
    @() GSPTB_HolmCorrection(uint8([0;1]));

    'Complex input', ...
    @() GSPTB_HolmCorrection([0.01;0.02+1i]);

    'NaN probability', ...
    @() GSPTB_HolmCorrection([0.01;NaN]);

    'All-NaN probabilities', ...
    @() GSPTB_HolmCorrection(nan(4,1));

    'Positive infinite probability', ...
    @() GSPTB_HolmCorrection([0.01;Inf]);

    'Negative infinite probability', ...
    @() GSPTB_HolmCorrection([0.01;-Inf]);

    'Negative probability', ...
    @() GSPTB_HolmCorrection([0.01;-0.01]);

    'Probability above one', ...
    @() GSPTB_HolmCorrection([0.01;1.01]);

    'Negative subnormal probability', ...
    @() GSPTB_HolmCorrection(-eps(0));

    'Probability immediately above one', ...
    @() GSPTB_HolmCorrection(1+eps);

    'Invalid single-precision probability', ...
    @() GSPTB_HolmCorrection(single([0.01;NaN]))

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


fprintf('Analytical scalar comparisons: %d\n', ...
    NumAnalyticalComparisons);

fprintf('Independent scalar comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('Historical-expression comparisons: %d\n', ...
    NumHistoricalComparisons);

fprintf('Monotonicity comparisons: %d\n', ...
    NumMonotonicityComparisons);

fprintf('Probability bound comparisons: %d\n', ...
    NumBoundComparisons);

fprintf('Ordering comparisons: %d\n', ...
    NumOrderingComparisons);

fprintf('Within-tie comparisons: %d\n', ...
    NumTieComparisons);

fprintf('Completely tied comparisons: %d\n', ...
    NumCompleteTieComparisons);

fprintf('Boundary probability comparisons: %d\n', ...
    NumBoundaryComparisons);

fprintf('Shape preservation comparisons: %d\n', ...
    NumShapeComparisons);

fprintf('Precision conversion comparisons: %d\n', ...
    NumPrecisionComparisons);

fprintf('Sequential decision comparisons: %d\n', ...
    NumDecisionComparisons);

fprintf('Significant decisions: %d\n', ...
    NumSignificant);

fprintf('Nonsignificant decisions: %d\n', ...
    NumNonsignificant);

fprintf('Near-boundary exclusions: %d\n', ...
    NumBoundaryExcluded);

fprintf('Exact-boundary decisions: %d\n', ...
    NumExactBoundaryDecisions);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));


fprintf('\n');


fprintf('Maximum analytical error: %.12g\n', ...
    MaxAnalyticalError);

fprintf('Maximum independent error: %.12g\n', ...
    MaxIndependentError);

fprintf('Maximum historical-expression error: %.12g\n', ...
    MaxHistoricalError);

fprintf('Maximum ordering error: %.12g\n', ...
    MaxOrderingError);

fprintf('Maximum single-double discrepancy: %.12g\n', ...
    MaxPrecisionError);

fprintf('Single-double tolerance: %.12g\n', ...
    PrecisionTolerance);


fprintf('\n');


fprintf('Total validation time: %.4f seconds\n', ...
    TotalRuntime);


assert(all(Passed), ...
    'One or more validation tests failed.');


fprintf('\n');

fprintf('All Holm correction tests passed.\n');


clear RNGCleanup;



%% Local functions

function P = GeneratePValues(M,Realization)
% Generate diverse synthetic p-value families.
%
% The distributions include broad uniform values,
% small probabilities, log-distributed probabilities,
% tied probabilities, and mixed boundary values.

    Mode = mod(Realization-1,5)+1;


    switch Mode

        case 1

            P = rand(M,1);


        case 2

            P = 0.05*rand(M,1);


        case 3

            P = 10.^(-12*rand(M,1));


        case 4

            P = round(1000*rand(M,1))/1000;


        case 5

            P = rand(M,1);


            P(1:3:end) = 0;

            P(2:5:end) = 1;

            P(3:7:end) = 0.001;
    end
end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted p-values
% using explicit nested loops.
%
% This implementation deliberately avoids cummax.

    OriginalSize = size(P);


    P = double(P(:));


    M = numel(P);


    [Sorted,Order] = sort(P,'ascend');


    AdjustedSorted = zeros(M,1);


    for i = 1:M

        CurrentMaximum = 0;


        for j = 1:i

            Weighted = (M-j+1)*Sorted(j);


            if Weighted > CurrentMaximum

                CurrentMaximum = Weighted;
            end
        end


        if CurrentMaximum > 1

            CurrentMaximum = 1;
        end


        AdjustedSorted(i) = CurrentMaximum;
    end


    Adjusted = zeros(M,1);


    for i = 1:M

        Adjusted(Order(i)) = AdjustedSorted(i);
    end


    Adjusted = reshape(Adjusted,OriginalSize);
end



function Adjusted = HistoricalHolmA(P)
% Reproduce the historical weighting expression
% used in Layer 1, Layers 3-5, and Layer 6A.
%
% The expression is evaluated on finite
% double-precision column vectors.

    P = P(:);


    [sp,idx] = sort(P,'ascend');


    m = numel(P);


    v = min(1,cummax((m-(0:m-1)').*sp));


    Adjusted = nan(m,1);

    Adjusted(idx) = v;
end



function Adjusted = HistoricalHolmB(P)
% Reproduce the historical weighting expression
% used in Layer 2 and Layer 7.
%
% The expression is evaluated on finite
% double-precision column vectors.

    P = P(:);


    [sorted,ord] = sort(P,'ascend');


    m = numel(P);


    adjSorted = min(1, ...
        cummax((m-(1:m)'+1).*sorted));


    Adjusted = nan(m,1);

    Adjusted(ord) = adjSorted;
end



function Rejected = SequentialHolm(P,Alpha)
% Independently implement the original sequential
% Holm rejection procedure using strict inequality.
%
% Stop at the first nonrejected hypothesis.

    OriginalSize = size(P);


    P = double(P(:));


    M = numel(P);


    [Sorted,Order] = sort(P,'ascend');


    Rejected = false(M,1);


    for i = 1:M

        Threshold = Alpha/(M-i+1);


        if Sorted(i) < Threshold

            Rejected(Order(i)) = true;

        else

            break;
        end
    end


    Rejected = reshape(Rejected,OriginalSize);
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