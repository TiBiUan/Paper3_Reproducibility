% Validate_ComputeContrastStatistics
%
% Validate Paper3_ComputeContrastStatistics using
% synthetic statistical contrasts and the original
% Paper 3 behavioral prediction partitions.
%
% DESCRIPTION
%
%   Verifies the orchestration of normalized AUC
%   computation, corrected resampled inference,
%   and family-level Holm correction.
%
%   Tests numerical agreement with delegated
%   functions and independent statistical
%   calculations.
%
%   Also verifies hypothesis ordering invariance,
%   preservation of complete correction families,
%   spectral integration conventions, numerical
%   precision, and invalid input rejection.
%
% REQUIREMENTS
%
%   Paper3_ComputeContrastStatistics
%   GSPTB_CompareCurves
%   GSPTB_ComputeNormalizedAUC
%   GSPTB_ComputeResamplingCorrection
%   GSPTB_CorrectedResampledTTest
%   GSPTB_HolmCorrection
%
%   Statistics and Machine Learning Toolbox
%
%   Inputs/Paper3_PredictionSplits.mat
%
% NOTES
%
%   - Synthetic prediction curves are used.
%
%   - The original archived partitions are used
%     to verify realized resampling inference.
%
%   - No imaging data are loaded.
%
%   - No prediction models are fitted.
%
%   - No existing archives are modified.
%
% SEE ALSO
%
%   Validate_CompareCurves,
%   Validate_HolmCorrection,
%   Validate_StatisticalInputs.



%% 1. Initialization

TotalTimer = tic;


ScriptDir = fileparts(mfilename('fullpath'));

RepoRoot = fileparts(ScriptDir);


addpath(genpath(fullfile(RepoRoot,'src')));

addpath(genpath(fullfile(RepoRoot,'config')));


if ~exist('ValidationOpts','var') || ...
        isempty(ValidationOpts)

    ValidationOpts = struct();
end


if ~isfield(ValidationOpts,'Root')

    ValidationOpts.Root = ...
        fullfile(RepoRoot,'Inputs');
end


Stream = RandStream('mt19937ar','Seed',271828);


Alpha = 0.05;

Tolerance = 1e-10;


NumTests = 14;

Passed = false(NumTests,1);


NumDelegationChecks = 0;

NumHolmChecks = 0;

NumIndependentChecks = 0;

NumOrderingChecks = 0;

NumFamilyChecks = 0;

NumThresholdChecks = 0;

NumSmallEffectChecks = 0;

NumSpectralChecks = 0;

NumPrecisionChecks = 0;

NumDegenerateChecks = 0;

NumPaper3Checks = 0;

NumArchivedChecks = 0;

NumRejected = 0;


MaxDelegationError = 0;

MaxHolmError = 0;

MaxIndependentError = 0;

MaxOrderingError = 0;

MaxSpectralError = 0;

MaxPrecisionError = 0;

MaxArchivedError = 0;


fprintf('\nContrast statistics validation\n');

fprintf('==============================\n\n');



%% 2. Reference statistical metadata

M = 100;


NumTrain = 700*ones(M,1);

NumTest = 175*ones(M,1);


Info = CreateInfo(NumTrain,NumTest);


assert(abs(Info.Correction-0.26) <= Tolerance);


X = unique([5:2:216,216])'/216;


NumCutoffs = numel(X);


assert(NumCutoffs == 107);


fprintf('Reference outer partitions: %d\n',M);

fprintf('Reference spectral cutoffs: %d\n', ...
    NumCutoffs);

fprintf('Nominal resampling correction: %.12g\n\n', ...
    Info.Correction);



%% 3. Test 1: Single-hypothesis family

C = CreateContrast(X,M,1,0.02,0.01,Stream);


Stats = Paper3_ComputeContrastStatistics( ...
    C,Info);


Expected = GSPTB_CompareCurves( ...
    C.X,C.A,C.B, ...
    Info.NumTrain,Info.NumTest,Alpha);


assert(Stats.NumContrasts == 1);

assert(Stats.NumSplits == M);

assert(Stats.Alpha == Alpha);


assert(strcmp(Stats.CorrectionMethod,'Holm'));


assert(isequaln( ...
    Stats.Results.Statistics,Expected));


assert(Stats.P == Expected.P);

assert(Stats.PHolm == Stats.P);


assert(Stats.Significant == ...
    (Stats.PHolm < Alpha));


assert(isequal(Stats.NumTrain,NumTrain));

assert(isequal(Stats.NumTest,NumTest));


assert(Stats.Results.NumCutoffs == NumCutoffs);


assert(isequal( ...
    Stats.Results.IntegrationBounds, ...
    [X(1),X(end)]));


assert(Stats.Results.IntegrationRange == ...
    X(end)-X(1));


assert(strcmp(Stats.Results.Name,C.Name));


assert(strcmp( ...
    Stats.Results.Comparison,C.Comparison));


assert(strcmp(Stats.Results.Session,C.Session));


assert(strcmp( ...
    Stats.Results.Direction,C.Direction));


Passed(1) = true;


fprintf('Test 1 passed: single-hypothesis family.\n');



%% 4. Test 2: Exact statistical delegation

FamilySizes = [1,4,8,16,20,24,28,32,48];


for n = 1:numel(FamilySizes)

    N = FamilySizes(n);


    C = CreateFamily(X,M,N,Stream);


    Stats = Paper3_ComputeContrastStatistics( ...
        C,Info,Alpha);


    for c = 1:N

        Expected = GSPTB_CompareCurves( ...
            C(c).X,C(c).A,C(c).B, ...
            NumTrain,NumTest,Alpha);


        assert(isequaln( ...
            Stats.Results(c).Statistics, ...
            Expected), ...
            'Delegated statistical output differs.');


        assert(Stats.P(c) == Expected.P);


        Error = abs(Stats.P(c)-Expected.P);


        MaxDelegationError = ...
            max(MaxDelegationError,Error);


        NumDelegationChecks = ...
            NumDelegationChecks+1;
    end
end


Passed(2) = true;


fprintf('Test 2 passed: exact statistical delegation.\n');

fprintf('  Exact delegated comparisons: %d\n', ...
    NumDelegationChecks);



%% 5. Test 3: Exact Holm delegation

for n = 1:numel(FamilySizes)

    N = FamilySizes(n);


    C = CreateFamily(X,M,N,Stream);


    Stats = Paper3_ComputeContrastStatistics( ...
        C,Info,Alpha);


    Expected = GSPTB_HolmCorrection(Stats.P);


    assert(isequal(Stats.PHolm,Expected));


    assert(isequal( ...
        Stats.Significant,Expected < Alpha));


    assert(isequal( ...
        [Stats.Results.PHolm]',Expected));


    assert(isequal( ...
        [Stats.Results.Significant]', ...
        Expected < Alpha));


    Error = max(abs(Stats.PHolm-Expected));


    MaxHolmError = max(MaxHolmError,Error);


    NumHolmChecks = NumHolmChecks+N;
end


Passed(3) = true;


fprintf('Test 3 passed: exact Holm delegation.\n');

fprintf('  Adjusted probabilities checked: %d\n', ...
    NumHolmChecks);



%% 6. Test 4: Independent statistical reference

for n = 1:numel(FamilySizes)

    N = FamilySizes(n);


    C = CreateFamily(X,M,N,Stream);


    Stats = Paper3_ComputeContrastStatistics( ...
        C,Info,Alpha);


    ExpectedP = zeros(N,1);


    for c = 1:N

        ExpectedP(c) = IndependentProbability( ...
            C(c),NumTrain,NumTest);


        Error = abs(Stats.P(c)-ExpectedP(c));


        assert(Error <= Tolerance, ...
            'Independent probability mismatch.');


        MaxIndependentError = ...
            max(MaxIndependentError,Error);


        NumIndependentChecks = ...
            NumIndependentChecks+1;
    end


    ExpectedHolm = IndependentHolm(ExpectedP);


    Error = max(abs( ...
        Stats.PHolm-ExpectedHolm));


    assert(Error <= Tolerance, ...
        'Independent Holm adjustment mismatch.');


    MaxIndependentError = ...
        max(MaxIndependentError,Error);


    NumIndependentChecks = ...
        NumIndependentChecks+N;
end


Passed(4) = true;


fprintf('Test 4 passed: independent statistical reference.\n');

fprintf('  Independent probability checks: %d\n', ...
    NumIndependentChecks);

fprintf('  Maximum independent error: %.12g\n', ...
    MaxIndependentError);



%% 7. Test 5: Hypothesis ordering invariance

N = 48;


C = CreateFamily(X,M,N,Stream);


Reference = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


NumPermutations = 100;


for p = 1:NumPermutations

    Order = randperm(Stream,N);


    Permuted = ...
        Paper3_ComputeContrastStatistics( ...
            C(Order),Info,Alpha);


    RestoredP = zeros(N,1);

    RestoredHolm = zeros(N,1);

    RestoredSignificance = false(N,1);


    RestoredP(Order) = Permuted.P;

    RestoredHolm(Order) = Permuted.PHolm;

    RestoredSignificance(Order) = ...
        Permuted.Significant;


    assert(isequal(RestoredP,Reference.P));


    assert(isequal( ...
        RestoredHolm,Reference.PHolm));


    assert(isequal( ...
        RestoredSignificance, ...
        Reference.Significant));


    Error = max(abs( ...
        RestoredHolm-Reference.PHolm));


    MaxOrderingError = ...
        max(MaxOrderingError,Error);


    for c = 1:N

        assert(isequaln( ...
            Permuted.Results(c), ...
            Reference.Results(Order(c))));
    end


    NumOrderingChecks = NumOrderingChecks+N;
end


Passed(5) = true;


fprintf('Test 5 passed: hypothesis ordering invariance.\n');

fprintf('  Random permutations: %d\n', ...
    NumPermutations);

fprintf('  Restored contrast comparisons: %d\n', ...
    NumOrderingChecks);



%% 8. Test 6: Complete correction families

% Construct four hypotheses with controlled
% unadjusted probabilities.
%
% Correcting them jointly must differ from
% correcting each hypothesis independently.

TargetP = [0.02,0.03,0.04,0.20];


N = numel(TargetP);


C = repmat(CreateContrast( ...
    X,M,1,0,0.01,Stream),N,1);


for c = 1:N

    C(c) = CreateTargetProbabilityContrast( ...
        X,Info,c,TargetP(c),0.01);
end


Joint = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


SeparateP = zeros(N,1);

SeparateHolm = zeros(N,1);

SeparateSignificant = false(N,1);


for c = 1:N

    Separate = Paper3_ComputeContrastStatistics( ...
        C(c),Info,Alpha);


    SeparateP(c) = Separate.P;

    SeparateHolm(c) = Separate.PHolm;

    SeparateSignificant(c) = ...
        Separate.Significant;
end


assert(max(abs(Joint.P-TargetP(:))) ...
    <= Tolerance);


assert(isequal(Joint.P,SeparateP));


assert(all(Joint.PHolm >= SeparateHolm));


assert(any(Joint.PHolm > SeparateHolm));


assert(nnz(SeparateSignificant) == 3);


assert(nnz(Joint.Significant) == 0);


NumFamilyChecks = N;


Passed(6) = true;


fprintf('Test 6 passed: complete correction families.\n');

fprintf('  Hypotheses: %d\n',N);

fprintf('  Significant under separate correction: %d\n', ...
    nnz(SeparateSignificant));

fprintf('  Significant under joint correction: %d\n', ...
    nnz(Joint.Significant));



%% 9. Test 7: Strict significance threshold

TargetP = [0.049,0.051];


for c = 1:numel(TargetP)

    C = CreateTargetProbabilityContrast( ...
        X,Info,c,TargetP(c),0.01);


    Stats = Paper3_ComputeContrastStatistics( ...
        C,Info,Alpha);


    assert(abs(Stats.P-TargetP(c)) ...
        <= Tolerance);


    assert(Stats.Significant == ...
        (TargetP(c) < Alpha));


    NumThresholdChecks = NumThresholdChecks+1;
end


% Set Alpha equal to the computed adjusted
% probability to test exact equality at the
% significance boundary.

C = CreateTargetProbabilityContrast( ...
    X,Info,1,0.05,0.01);


Reference = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


BoundaryAlpha = Reference.PHolm;


Stats = Paper3_ComputeContrastStatistics( ...
    C,Info,BoundaryAlpha);


assert(Stats.PHolm == BoundaryAlpha);


assert(~Stats.Significant, ...
    'Equality with Alpha must not be significant.');


NumThresholdChecks = NumThresholdChecks+1;


% Repeat the boundary test for a complete family.

C = CreateFamily(X,M,16,Stream);


Reference = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


Eligible = find( ...
    Reference.PHolm > 0 & ...
    Reference.PHolm < 1);


assert(~isempty(Eligible));


for i = 1:numel(Eligible)

    c = Eligible(i);


    BoundaryAlpha = Reference.PHolm(c);


    Stats = Paper3_ComputeContrastStatistics( ...
        C,Info,BoundaryAlpha);


    assert(isequal( ...
        Stats.PHolm,Reference.PHolm));


    assert(~Stats.Significant(c));


    assert(isequal( ...
        Stats.Significant, ...
        Stats.PHolm < BoundaryAlpha));


    NumThresholdChecks = ...
        NumThresholdChecks+1;
end


Passed(7) = true;


fprintf('Test 7 passed: strict significance threshold.\n');

fprintf('  Significance boundary checks: %d\n', ...
    NumThresholdChecks);



%% 10. Test 8: Preserve small effects

% Construct one substantial effect and three
% smaller effects.
%
% The substantial effect has an unadjusted
% probability below 0.05 but loses significance
% when all four hypotheses are corrected jointly.

TargetP = [0.02,0.20,0.40,0.80];

TargetSD = [0.04,0.001,0.001,0.001];


N = numel(TargetP);


C = repmat(CreateContrast( ...
    X,M,1,0,0.01,Stream),N,1);


for c = 1:N

    C(c) = CreateTargetProbabilityContrast( ...
        X,Info,c,TargetP(c),TargetSD(c));
end


Effects = zeros(N,1);


for c = 1:N

    AUC_A = IndependentAUC( ...
        C(c).X,C(c).A);

    AUC_B = IndependentAUC( ...
        C(c).X,C(c).B);


    Effects(c) = mean(AUC_B-AUC_A);
end


assert(abs(Effects(1)) >= 0.01);


assert(all(abs(Effects(2:end)) < 0.01));


Complete = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


Reduced = Paper3_ComputeContrastStatistics( ...
    C(1),Info,Alpha);


assert(Complete.NumContrasts == N);


assert(numel(Complete.Results) == N);


assert(Complete.P(1) == Reduced.P);


assert(Complete.PHolm(1) > Reduced.PHolm);


assert(~Complete.Significant(1));


assert(Reduced.Significant);


assert(all(Complete.PHolm >= Complete.P));


NumSmallEffectChecks = N;


Passed(8) = true;


fprintf('Test 8 passed: preservation of small effects.\n');

fprintf('  Retained hypotheses: %d\n',N);

fprintf('  Substantial effect: %.12g\n',Effects(1));

fprintf('  Largest small effect: %.12g\n', ...
    max(abs(Effects(2:end))));

fprintf('  Complete-family adjusted p: %.12g\n', ...
    Complete.PHolm(1));

fprintf('  Reduced-family adjusted p: %.12g\n', ...
    Reduced.PHolm);



%% 11. Test 9: Mixed spectral integration support

SpectralGrids = { ...
    (0.025:0.025:1)', ...
    X, ...
    X(1:end-1), ...
    [0.05;0.10;0.25;0.50;0.75;1], ...
    [0.10;0.13;0.27;0.61;0.92], ...
    [0.25;0.75]};


N = numel(SpectralGrids);


C = repmat(CreateContrast( ...
    X,M,1,0.02,0.01,Stream),N,1);


for c = 1:N

    C(c) = CreateContrast( ...
        SpectralGrids{c},M,c, ...
        0.02,0.01,Stream);
end


Stats = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


for c = 1:N

    CurrentX = SpectralGrids{c};


    Expected = GSPTB_CompareCurves( ...
        CurrentX,C(c).A,C(c).B, ...
        NumTrain,NumTest,Alpha);


    assert(isequaln( ...
        Stats.Results(c).Statistics,Expected));


    assert(isequal( ...
        Stats.Results(c).X,CurrentX));


    assert(Stats.Results(c).NumCutoffs == ...
        numel(CurrentX));


    assert(isequal( ...
        Stats.Results(c).IntegrationBounds, ...
        [CurrentX(1),CurrentX(end)]));


    assert(Stats.Results(c).IntegrationRange == ...
        CurrentX(end)-CurrentX(1));


    ExpectedP = IndependentProbability( ...
        C(c),NumTrain,NumTest);


    Error = abs(Stats.P(c)-ExpectedP);


    assert(Error <= Tolerance);


    MaxSpectralError = ...
        max(MaxSpectralError,Error);


    NumSpectralChecks = NumSpectralChecks+1;
end



%% 11.1. Explicit terminal cutoff exclusion

% The alternative differs strongly from the
% reference at the terminal cutoff only.
%
% Excluding that cutoff must remove the effect.

Full = CreateContrast(X,M,1,0,0,Stream);


Full.B = Full.A;


Full.B(end,:) = Full.A(end,:)+0.5;


Restricted = Full;


Restricted.Name = 'RestrictedSupport';

Restricted.X = Full.X(1:end-1);

Restricted.A = Full.A(1:end-1,:);

Restricted.B = Full.B(1:end-1,:);


Stats = Paper3_ComputeContrastStatistics( ...
    [Full;Restricted],Info,Alpha);


assert(Stats.P(1) < Alpha);


assert(Stats.P(2) == 1);


assert(Stats.Results(1).NumCutoffs == 107);


assert(Stats.Results(2).NumCutoffs == 106);


NumSpectralChecks = NumSpectralChecks+2;


Passed(9) = true;


fprintf('Test 9 passed: mixed spectral support.\n');

fprintf('  Spectral configurations checked: %d\n', ...
    NumSpectralChecks);

fprintf('  Maximum independent error: %.12g\n', ...
    MaxSpectralError);



%% 12. Test 10: Numerical precision

N = 24;


DoubleFamily = CreateFamily(X,M,N,Stream);


SingleFamily = DoubleFamily;


for c = 1:N

    SingleFamily(c).A = ...
        single(DoubleFamily(c).A);


    SingleFamily(c).B = ...
        single(DoubleFamily(c).B);
end


DoubleStats = ...
    Paper3_ComputeContrastStatistics( ...
        DoubleFamily,Info,Alpha);


SingleStats = ...
    Paper3_ComputeContrastStatistics( ...
        SingleFamily,Info,Alpha);


for c = 1:N

    ExpectedDouble = GSPTB_CompareCurves( ...
        DoubleFamily(c).X, ...
        DoubleFamily(c).A, ...
        DoubleFamily(c).B, ...
        NumTrain,NumTest,Alpha);


    ExpectedSingle = GSPTB_CompareCurves( ...
        SingleFamily(c).X, ...
        SingleFamily(c).A, ...
        SingleFamily(c).B, ...
        NumTrain,NumTest,Alpha);


    assert(isequaln( ...
        DoubleStats.Results(c).Statistics, ...
        ExpectedDouble));


    assert(isequaln( ...
        SingleStats.Results(c).Statistics, ...
        ExpectedSingle));


    assert(strcmp( ...
        DoubleStats.Results(c).PrecisionA, ...
        'double'));


    assert(strcmp( ...
        DoubleStats.Results(c).PrecisionB, ...
        'double'));


    assert(strcmp( ...
        SingleStats.Results(c).PrecisionA, ...
        'single'));


    assert(strcmp( ...
        SingleStats.Results(c).PrecisionB, ...
        'single'));


    NumPrecisionChecks = NumPrecisionChecks+2;
end


Error = max(abs(DoubleStats.P-SingleStats.P));


MaxPrecisionError = max(MaxPrecisionError,Error);


% Precision differences are reported rather than
% requiring exact single/double equivalence.

assert(Error <= 1e-4, ...
    'Unexpectedly large precision difference.');



%% 12.1. Mixed precision across hypotheses

Mixed = DoubleFamily;


Mixed(2:2:end) = SingleFamily(2:2:end);


MixedStats = Paper3_ComputeContrastStatistics( ...
    Mixed,Info,Alpha);


for c = 1:N

    if mod(c,2) == 0

        Expected = SingleStats.Results(c);

    else

        Expected = DoubleStats.Results(c);
    end


    assert(isequaln( ...
        MixedStats.Results(c).Statistics, ...
        Expected.Statistics));


    assert(MixedStats.P(c) == Expected.P);


    NumPrecisionChecks = NumPrecisionChecks+1;
end


Passed(10) = true;


fprintf('Test 10 passed: numerical precision.\n');

fprintf('  Precision-specific comparisons: %d\n', ...
    NumPrecisionChecks);

fprintf('  Maximum single/double p difference: %.12g\n', ...
    MaxPrecisionError);



%% 13. Test 11: Degenerate contrasts

C = repmat(CreateContrast( ...
    X,M,1,0,0,Stream),3,1);


for c = 1:3

    C(c).Name = sprintf('Degenerate_%02d',c);

    C(c).Comparison = C(c).Name;


    C(c).A = zeros(NumCutoffs,M);
end


C(1).B = zeros(NumCutoffs,M);

C(2).B = 0.125*ones(NumCutoffs,M);

C(3).B = -0.125*ones(NumCutoffs,M);


Stats = Paper3_ComputeContrastStatistics( ...
    C,Info,Alpha);


assert(isequal(Stats.P,[1;0;0]));


assert(isequal(Stats.PHolm,[1;0;0]));


assert(isequal( ...
    Stats.Significant,[false;true;true]));


for c = 1:3

    Expected = GSPTB_CompareCurves( ...
        C(c).X,C(c).A,C(c).B, ...
        NumTrain,NumTest,Alpha);


    assert(isequaln( ...
        Stats.Results(c).Statistics,Expected));


    NumDegenerateChecks = ...
        NumDegenerateChecks+1;
end


Passed(11) = true;


fprintf('Test 11 passed: degenerate contrasts.\n');

fprintf('  Degenerate hypotheses checked: %d\n', ...
    NumDegenerateChecks);



%% 14. Test 12: Paper 3 hypothesis families

% Historical hypothesis counts:
%
%   Layer 1: 28
%   Layer 2: 16
%   Layer 3:  8
%   Layer 4: 20
%   Layer 5: 24
%   Layer 6: 32
%   Layer 7: 48

LayerFamilySizes = [28,16,8,20,24,32,48];


LayerGrids = { ...
    (0.025:0.025:1)', ...
    X,X,X,X,X,X};


TotalHypotheses = 0;


for Layer = 1:7

    N = LayerFamilySizes(Layer);


    C = CreateFamily( ...
        LayerGrids{Layer},M,N,Stream);


    % Preserve the historical integration
    % precision of Layers 2 and 7.

    if ismember(Layer,[2,7])

        for c = 1:N

            C(c).A = single(C(c).A);

            C(c).B = single(C(c).B);
        end
    end


    % Layer 7 contains 24 hypotheses involving
    % joint features, evaluated over the
    % restricted spectral support.

    if Layer == 7

        for c = 25:48

            C(c).X = C(c).X(1:end-1);

            C(c).A = C(c).A(1:end-1,:);

            C(c).B = C(c).B(1:end-1,:);
        end
    end


    Stats = Paper3_ComputeContrastStatistics( ...
        C,Info,Alpha);


    assert(Stats.NumContrasts == N);


    assert(numel(Stats.P) == N);


    assert(numel(Stats.PHolm) == N);


    assert(numel(Stats.Results) == N);


    assert(isequal( ...
        Stats.PHolm, ...
        GSPTB_HolmCorrection(Stats.P)));


    for c = 1:N

        Expected = GSPTB_CompareCurves( ...
            C(c).X,C(c).A,C(c).B, ...
            NumTrain,NumTest,Alpha);


        assert(isequaln( ...
            Stats.Results(c).Statistics, ...
            Expected));


        NumPaper3Checks = NumPaper3Checks+1;
    end


    TotalHypotheses = TotalHypotheses+N;


    fprintf('  Layer %d: %d hypotheses verified.\n', ...
        Layer,N);
end


assert(TotalHypotheses == 176);


Passed(12) = true;


fprintf('Test 12 passed: Paper 3 hypothesis families.\n');

fprintf('  Complete correction families: 7\n');

fprintf('  Total hypotheses: %d\n',TotalHypotheses);



%% 15. Test 13: Archived prediction partitions

PartitionFile = fullfile( ...
    ValidationOpts.Root, ...
    'Paper3_PredictionSplits.mat');


assert(isfile(PartitionFile), ...
    'Archived partition file not found: %s', ...
    PartitionFile);


Loaded = load(PartitionFile,'PredSplits');


PredSplits = Loaded.PredSplits;


assert(isstruct(PredSplits) && ...
    isscalar(PredSplits));


M = numel(PredSplits.tt);


assert(M == 100);


ArchivedTrain = zeros(M,1);

ArchivedTest = zeros(M,1);


for m = 1:M

    ArchivedTrain(m) = ...
        numel(PredSplits.tt{m});


    ArchivedTest(m) = ...
        numel(PredSplits.leftout{m});


    assert(ArchivedTrain(m)+ ...
        ArchivedTest(m) == 875);
end


ArchivedInfo = CreateInfo( ...
    ArchivedTrain,ArchivedTest);


assert(abs(ArchivedInfo.Correction- ...
    0.258842007497) <= 1e-12);


N = 48;


C = CreateFamily(X,M,N,Stream);


ArchivedStats = ...
    Paper3_ComputeContrastStatistics( ...
        C,ArchivedInfo,Alpha);


NominalStats = ...
    Paper3_ComputeContrastStatistics( ...
        C,Info,Alpha);


ExpectedP = zeros(N,1);


for c = 1:N

    ExpectedP(c) = IndependentProbability( ...
        C(c),ArchivedTrain,ArchivedTest);


    Expected = GSPTB_CompareCurves( ...
        C(c).X,C(c).A,C(c).B, ...
        ArchivedTrain,ArchivedTest,Alpha);


    assert(isequaln( ...
        ArchivedStats.Results(c).Statistics, ...
        Expected));


    Error = abs( ...
        ArchivedStats.P(c)-ExpectedP(c));


    assert(Error <= Tolerance);


    MaxArchivedError = ...
        max(MaxArchivedError,Error);


    NumArchivedChecks = NumArchivedChecks+1;
end


ExpectedHolm = IndependentHolm(ExpectedP);


Error = max(abs( ...
    ArchivedStats.PHolm-ExpectedHolm));


assert(Error <= Tolerance);


MaxArchivedError = max(MaxArchivedError,Error);


NumArchivedChecks = NumArchivedChecks+N;


assert(isequal( ...
    ArchivedStats.NumTrain,ArchivedTrain));


assert(isequal( ...
    ArchivedStats.NumTest,ArchivedTest));


assert(ArchivedStats.Correction < ...
    NominalStats.Correction);


assert(all(ArchivedStats.P <= ...
    NominalStats.P+Tolerance));


MaxCorrectionImpact = max(abs( ...
    ArchivedStats.P-NominalStats.P));


Passed(13) = true;


fprintf('Test 13 passed: archived prediction partitions.\n');

fprintf('  Archived outer partitions: %d\n',M);

fprintf('  Statistical probability checks: %d\n', ...
    NumArchivedChecks);

fprintf('  Nominal correction: %.12g\n', ...
    NominalStats.Correction);

fprintf('  Realized correction: %.12g\n', ...
    ArchivedStats.Correction);

fprintf('  Maximum nominal/realized p difference: %.12g\n', ...
    MaxCorrectionImpact);

fprintf('  Maximum independent error: %.12g\n', ...
    MaxArchivedError);



%% 16. Test 14: Invalid input rejection

C = CreateFamily(X,M,4,Stream);


Cases = cell(0,3);



%% 16.1. Contrast structure

Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        [],Info,Alpha), ...
    'Empty contrast family', ...
    'nonempty structure vector'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        42,Info,Alpha), ...
    'Nonstructure contrast family', ...
    'nonempty structure vector'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        reshape(C,2,2),Info,Alpha), ...
    'Nonvector contrast family', ...
    'nonempty structure vector'};


Fields = { ...
    'Name','Comparison','Session', ...
    'Direction','X','A','B'};


for f = 1:numel(Fields)

    Bad = rmfield(C,Fields{f});


    Cases(end+1,:) = { ...
        @() Paper3_ComputeContrastStatistics( ...
            Bad,Info,Alpha), ...
        ['Missing contrast field ',Fields{f}], ...
        ['Missing field: Contrasts.',Fields{f}]};
end



%% 16.2. Hypothesis identifiers

Bad = C;

Bad(2).Name = Bad(1).Name;


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Duplicate contrast identifiers', ...
    'Contrast names must be unique'};


Fields = {'Name','Comparison','Session','Direction'};


for f = 1:numel(Fields)

    Bad = C;

    Bad(1).(Fields{f}) = '   ';


    Cases(end+1,:) = { ...
        @() Paper3_ComputeContrastStatistics( ...
            Bad,Info,Alpha), ...
        ['Empty label ',Fields{f}], ...
        'nonempty character vector'};
end


Bad = C;

Bad(1).Session = 'REST3';


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Unknown acquisition session', ...
    'Invalid session'};


Bad = C;

Bad(1).Direction = 'middle';


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Unknown filtering direction', ...
    'Invalid direction'};



%% 16.3. Statistical metadata

Fields = { ...
    'NumSplits','NumTrain','NumTest', ...
    'Correction','SessionNames','DirectionNames'};


for f = 1:numel(Fields)

    BadInfo = rmfield(Info,Fields{f});


    Cases(end+1,:) = { ...
        @() Paper3_ComputeContrastStatistics( ...
            C,BadInfo,Alpha), ...
        ['Missing statistical field ',Fields{f}], ...
        ['Missing field: Info.',Fields{f}]};
end


BadInfo = Info;

BadInfo.NumSplits = 1;


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        C,BadInfo,Alpha), ...
    'Insufficient outer partitions','>= 2'};


BadInfo = Info;

BadInfo.NumTrain(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        C,BadInfo,Alpha), ...
    'Incorrect partition size count', ...
    'Partition sizes must match'};


BadInfo = Info;

BadInfo.NumTest(1) = 0;


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        C,BadInfo,Alpha), ...
    'Empty outer test partition','positive'};


BadInfo = Info;

BadInfo.Correction = Info.Correction+0.01;


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        C,BadInfo,Alpha), ...
    'Inconsistent resampling correction', ...
    'Inconsistent statistical resampling correction'};


BadInfo = Info;

BadInfo.SessionNames = {'REST2','REST1'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        C,BadInfo,Alpha), ...
    'Reordered session definitions', ...
    'Unexpected acquisition session definitions'};


BadInfo = Info;

BadInfo.DirectionNames = {'high','low'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        C,BadInfo,Alpha), ...
    'Reordered direction definitions', ...
    'Unexpected filtering direction definitions'};



%% 16.4. Invalid curve dimensions and values

Bad = C;

Bad(1).A(:,end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Incorrect reference split count', ...
    'Incorrect number of splits'};


Bad = C;

Bad(1).B(:,end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Incorrect alternative split count', ...
    'Incorrect number of splits'};


Bad = C;

Bad(1).X(2) = Bad(1).X(1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Repeated spectral coordinate',''};


Bad = C;

Bad(1).X = flip(Bad(1).X);


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Decreasing spectral coordinates',''};


Bad = C;

Bad(1).A(end,:) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Incompatible spectral dimensions',''};


Bad = C;

Bad(1).A(1,1) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'NaN reference performance',''};


Bad = C;

Bad(1).B(1,1) = Inf;


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Infinite alternative performance',''};


Bad = C;

Bad(1).B = complex(Bad(1).B,1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeContrastStatistics( ...
        Bad,Info,Alpha), ...
    'Complex alternative performance',''};



%% 16.5. Invalid significance thresholds

InvalidAlpha = {0,1,-0.1,1.1,NaN,Inf,[0.01,0.05]};


for a = 1:numel(InvalidAlpha)

    CurrentAlpha = InvalidAlpha{a};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeContrastStatistics( ...
            C,Info,CurrentAlpha), ...
        sprintf('Invalid Alpha case %d',a),''};
end



%% 16.6. Execute rejection tests

for c = 1:size(Cases,1)

    ExpectFailure( ...
        Cases{c,1},Cases{c,2},Cases{c,3});


    NumRejected = NumRejected+1;
end


assert(NumRejected == size(Cases,1));


Passed(14) = true;


fprintf('Test 14 passed: invalid input rejection.\n');

fprintf('  Invalid inputs rejected: %d/%d\n', ...
    NumRejected,size(Cases,1));



%% 17. Global validation summary

assert(all(Passed), ...
    'One or more validation tests failed.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);

fprintf('Exact delegated comparisons: %d\n', ...
    NumDelegationChecks);

fprintf('Exact Holm comparisons: %d\n', ...
    NumHolmChecks);

fprintf('Independent probability checks: %d\n', ...
    NumIndependentChecks);

fprintf('Hypothesis ordering comparisons: %d\n', ...
    NumOrderingChecks);

fprintf('Correction family checks: %d\n', ...
    NumFamilyChecks);

fprintf('Significance boundary checks: %d\n', ...
    NumThresholdChecks);

fprintf('Small-effect family checks: %d\n', ...
    NumSmallEffectChecks);

fprintf('Spectral support checks: %d\n', ...
    NumSpectralChecks);

fprintf('Precision-specific comparisons: %d\n', ...
    NumPrecisionChecks);

fprintf('Degenerate contrast checks: %d\n', ...
    NumDegenerateChecks);

fprintf('Paper 3 hypotheses checked: %d\n', ...
    NumPaper3Checks);

fprintf('Archived probability checks: %d\n', ...
    NumArchivedChecks);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumRejected,size(Cases,1));


fprintf('\nMaximum numerical errors\n');

fprintf('  Statistical delegation: %.12g\n', ...
    MaxDelegationError);

fprintf('  Holm delegation: %.12g\n', ...
    MaxHolmError);

fprintf('  Independent reference: %.12g\n', ...
    MaxIndependentError);

fprintf('  Hypothesis ordering: %.12g\n', ...
    MaxOrderingError);

fprintf('  Spectral support: %.12g\n', ...
    MaxSpectralError);

fprintf('  Single/double p difference: %.12g\n', ...
    MaxPrecisionError);

fprintf('  Archived partition reference: %.12g\n', ...
    MaxArchivedError);


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll contrast statistics tests passed.\n');



%% Local functions

function Info = CreateInfo(NumTrain,NumTest)
% Construct statistical metadata independently
% from the production archive validator.



    Info = struct();


    Info.NumSplits = numel(NumTrain);


    Info.NumTrain = NumTrain(:);

    Info.NumTest = NumTest(:);


    Info.Correction = ...
        1/Info.NumSplits + ...
        mean(Info.NumTest./Info.NumTrain);


    Info.SessionNames = {'REST1','REST2'};

    Info.DirectionNames = {'low','high'};

end



function C = CreateContrast(X,M,Index,Effect,SD,Stream)
% Construct deterministic synthetic performance
% curves with split-dependent paired differences.



    X = X(:);


    NK = numel(X);


    C = struct();


    C.Name = sprintf('Contrast_%03d',Index);


    ComparisonIndex = ceil(Index/4);


    C.Comparison = sprintf( ...
        'Comparison_%03d',ComparisonIndex);


    Position = mod(Index-1,4);


    Sessions = {'REST1','REST2'};

    Directions = {'low','high'};


    C.Session = Sessions{floor(Position/2)+1};

    C.Direction = Directions{mod(Position,2)+1};


    C.X = X;


    Baseline = 0.05+0.1*X;


    C.A = Baseline + ...
        0.01*randn(Stream,NK,M);


    SplitEffects = Effect + ...
        SD*randn(Stream,1,M);


    Shape = 0.8+0.4*X;


    C.B = C.A+Shape.*SplitEffects;

end



function C = CreateFamily(X,M,N,Stream)
% Construct a family with varying effect
% magnitudes, directions, and variability.



    C = repmat(CreateContrast( ...
        X,M,1,0,0.01,Stream),N,1);


    Effects = linspace(-0.04,0.04,N);


    for c = 1:N

        SD = 0.005+0.025*rand(Stream,1);


        C(c) = CreateContrast( ...
            X,M,c,Effects(c),SD,Stream);
    end

end



function C = CreateTargetProbabilityContrast( ...
    X,Info,Index,TargetP,SD)
% Construct a contrast with a prescribed
% corrected resampled t-test probability.



    M = Info.NumSplits;


    X = X(:);


    NK = numel(X);


    Z = linspace(-1,1,M);


    Z = Z-mean(Z);

    Z = Z/std(Z,0);


    TargetT = -tinv(TargetP/2,M-1);


    Effect = TargetT*SD*sqrt(Info.Correction);


    Differences = Effect+SD*Z;


    C = struct();


    C.Name = sprintf('Target_%03d',Index);

    C.Comparison = C.Name;


    C.Session = 'REST1';

    C.Direction = 'low';


    C.X = X;


    C.A = zeros(NK,M);


    C.B = repmat(Differences,NK,1);

end



function AUC = IndependentAUC(X,Y)
% Independently integrate double-precision
% performance curves using explicit trapezoids.



    X = double(X(:));

    Y = double(Y);


    Widths = diff(X);


    Heights = ...
        (Y(1:end-1,:)+Y(2:end,:))/2;


    AUC = sum(Widths.*Heights,1)'/ ...
        (X(end)-X(1));

end



function P = IndependentProbability(C,NumTrain,NumTest)
% Independently compute a corrected resampled
% t-test probability from performance curves.
%
% Used with double-precision synthetic curves.



    AUC_A = IndependentAUC(C.X,C.A);

    AUC_B = IndependentAUC(C.X,C.B);


    D = AUC_B-AUC_A;


    M = numel(D);


    MeanDifference = sum(D)/M;


    Centered = D-MeanDifference;


    Variance = sum(Centered.^2)/(M-1);


    Correction = ...
        1/M+sum(NumTest(:)./NumTrain(:))/M;


    if all(D == D(1))

        if D(1) == 0

            P = 1;

        else

            P = 0;
        end

        return;
    end


    SE = sqrt(Correction*Variance);


    T = MeanDifference/SE;


    DF = M-1;


    % Independent two-sided Student probability
    % expressed using the incomplete beta function.

    BetaArgument = DF/(DF+T^2);


    P = betainc(BetaArgument,DF/2,0.5);

end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted
% probabilities using a sequential loop.



    P = P(:);


    N = numel(P);


    [Sorted,Order] = sort(P,'ascend');


    AdjustedSorted = zeros(N,1);


    RunningMaximum = 0;


    for i = 1:N

        Candidate = (N-i+1)*Sorted(i);


        RunningMaximum = ...
            max(RunningMaximum,Candidate);


        AdjustedSorted(i) = ...
            min(1,RunningMaximum);
    end


    Adjusted = zeros(N,1);


    for i = 1:N

        Adjusted(Order(i)) = AdjustedSorted(i);
    end

end



function ExpectFailure(Action,Description,ExpectedMessage)
% Verify rejection of an invalid input and,
% where specified, its diagnostic message.



    Rejected = false;


    try

        Action();

    catch ME

        Rejected = true;


        if ~isempty(ExpectedMessage)

            assert(contains( ...
                ME.message,ExpectedMessage, ...
                'IgnoreCase',true), ...
                ['Unexpected rejection reason for %s.\n' ...
                 'Expected: %s\nActual: %s'], ...
                Description,ExpectedMessage,ME.message);
        end


        fprintf('  Rejected: %s\n',Description);

        fprintf('    %s\n',ME.message);
    end


    assert(Rejected, ...
        'Invalid input was accepted: %s.',Description);

end