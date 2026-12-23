% Validate_ComputeCrossSessionFindings
%
% Validate Paper3_ComputeCrossSessionFindings using
% synthetic statistical families and end-to-end
% statistical computations.
%
% DESCRIPTION
%
%   Verifies cross-session hypothesis matching,
%   statistical significance, directional consistency,
%   and minimum effect magnitude criteria.
%
%   Tests all combinations of reporting criteria,
%   exact numerical boundaries, hypothesis ordering,
%   spectral support compatibility, and invalid
%   input rejection.
%
%   Also verifies integration with the statistical
%   engine for all seven Paper 3 hypothesis families.
%
% REQUIREMENTS
%
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeContrastStatistics
%   GSPTB_CompareCurves
%   GSPTB_ComputeNormalizedAUC
%   GSPTB_ComputeResamplingCorrection
%   GSPTB_CorrectedResampledTTest
%   GSPTB_HolmCorrection
%
%   Statistics and Machine Learning Toolbox
%
% NOTES
%
%   - No imaging data are loaded.
%
%   - No empirical prediction archives are required.
%
%   - Synthetic statistical structures are used
%     to isolate reporting decisions from numerical
%     statistical computations.
%
%   - End-to-end tests additionally construct
%     statistical results from synthetic prediction
%     curves.
%
%   - No existing archives are modified.
%
% SEE ALSO
%
%   Validate_ComputeContrastStatistics,
%   Validate_StatisticalInputs,
%   Validate_CompareCurves.



%% 1. Initialization

TotalTimer = tic;


ScriptDir = fileparts(mfilename('fullpath'));

RepoRoot = fileparts(ScriptDir);


addpath(genpath(fullfile(RepoRoot,'src')));

addpath(genpath(fullfile(RepoRoot,'config')));


Stream = RandStream('mt19937ar','Seed',271828);


Alpha = 0.05;

MinAbsDeltaAUC = 0.01;


NumTests = 12;

Passed = false(NumTests,1);


NumMetadataChecks = 0;

NumCriteriaChecks = 0;

NumDirectionChecks = 0;

NumMagnitudeChecks = 0;

NumSignificanceChecks = 0;

NumOrderingChecks = 0;

NumMatchingChecks = 0;

NumCustomThresholdChecks = 0;

NumSpectralChecks = 0;

NumPaper3Hypotheses = 0;

NumPaper3Findings = 0;

NumEndToEndChecks = 0;


NumRejected = 0;

NumExpectedRejected = 0;


MaxEffectError = 0;

MaxProbabilityError = 0;


fprintf('\nCross-session findings validation\n');

fprintf('=================================\n\n');



%% 2. Reference statistical family

Stats = CreateStats( ...
    [0.025,0.018], ...
    [0.012,0.021],Alpha);


X = unique([5:2:216,216])'/216;


fprintf('Significance threshold: %.12g\n',Alpha);

fprintf('Minimum absolute effect: %.12g\n\n', ...
    MinAbsDeltaAUC);



%% 3. Test 1: Output structure and metadata

F = Paper3_ComputeCrossSessionFindings(Stats);


ExpectedFields = { ...
    'Comparison', ...
    'Direction', ...
    'Name_REST1', ...
    'Name_REST2', ...
    'Index_REST1', ...
    'Index_REST2', ...
    'DeltaAUC_REST1', ...
    'DeltaAUC_REST2', ...
    'P_REST1', ...
    'P_REST2', ...
    'PHolm_REST1', ...
    'PHolm_REST2', ...
    'Significant_REST1', ...
    'Significant_REST2', ...
    'LargeEnough_REST1', ...
    'LargeEnough_REST2', ...
    'BothSignificant', ...
    'SameDirection', ...
    'BothLargeEnough', ...
    'Replicated', ...
    'RetainInMainText', ...
    'Alpha', ...
    'MinAbsDeltaAUC'};


assert(isscalar(F));


assert(isequal( ...
    sort(fieldnames(F)), ...
    sort(ExpectedFields(:))), ...
    'Unexpected cross-session finding fields.');


Checks = [ ...
    strcmp(F.Comparison,'Comparison_001'); ...
    strcmp(F.Direction,'low'); ...
    strcmp(F.Name_REST1,Stats.Results(1).Name); ...
    strcmp(F.Name_REST2,Stats.Results(2).Name); ...
    F.Index_REST1 == 1; ...
    F.Index_REST2 == 2; ...
    F.DeltaAUC_REST1 == 0.025; ...
    F.DeltaAUC_REST2 == 0.018; ...
    F.P_REST1 == Stats.P(1); ...
    F.P_REST2 == Stats.P(2); ...
    F.PHolm_REST1 == 0.012; ...
    F.PHolm_REST2 == 0.021; ...
    F.Significant_REST1; ...
    F.Significant_REST2; ...
    F.LargeEnough_REST1; ...
    F.LargeEnough_REST2; ...
    F.BothSignificant; ...
    F.SameDirection; ...
    F.BothLargeEnough; ...
    F.Replicated; ...
    F.RetainInMainText; ...
    F.Alpha == Alpha; ...
    F.MinAbsDeltaAUC == MinAbsDeltaAUC];


assert(all(Checks), ...
    'Incorrect cross-session finding metadata.');


NumMetadataChecks = numel(Checks)+2;


% Explicit and empty threshold inputs must
% reproduce the default output exactly.

Explicit = Paper3_ComputeCrossSessionFindings( ...
    Stats,MinAbsDeltaAUC);


Default = Paper3_ComputeCrossSessionFindings( ...
    Stats,[]);


assert(isequaln(F,Explicit));

assert(isequaln(F,Default));


NumMetadataChecks = NumMetadataChecks+2;


Passed(1) = true;


fprintf('Test 1 passed: output structure and metadata.\n');

fprintf('  Metadata checks: %d\n',NumMetadataChecks);



%% 4. Test 2: All reporting criterion combinations

% Enumerate all eight combinations of:
%
%   BothSignificant
%   SameDirection
%   BothLargeEnough

Expected = logical(dec2bin(0:7,3)-'0');


Effects = zeros(8,2);

Probabilities = zeros(8,2);


for f = 1:8

    Effects(f,:) = [0.025,0.018];

    Probabilities(f,:) = [0.012,0.021];


    if ~Expected(f,1)

        Probabilities(f,2) = 0.08;
    end


    if ~Expected(f,3)

        Effects(f,2) = 0.005;
    end


    if ~Expected(f,2)

        Effects(f,2) = -Effects(f,2);
    end
end


Family = CreateStats(Effects,Probabilities,Alpha);


F = Paper3_ComputeCrossSessionFindings( ...
    Family,MinAbsDeltaAUC);


Observed = [ ...
    [F.BothSignificant]', ...
    [F.SameDirection]', ...
    [F.BothLargeEnough]'];


assert(isequal(Observed,Expected));


ExpectedReplicated = ...
    Expected(:,1) & Expected(:,2);


ExpectedRetained = all(Expected,2);


assert(isequal( ...
    [F.Replicated]',ExpectedReplicated));


assert(isequal( ...
    [F.RetainInMainText]',ExpectedRetained));


assert(numel(F) == 8);


assert(nnz([F.Replicated]) == 2);


assert(nnz([F.RetainInMainText]) == 1);


NumCriteriaChecks = size(Expected,1);


Passed(2) = true;


fprintf('Test 2 passed: all reporting criteria.\n');

fprintf('  Criterion combinations checked: %d\n', ...
    NumCriteriaChecks);

fprintf('  Replicated findings: %d\n', ...
    nnz([F.Replicated]));

fprintf('  Retained findings: %d\n', ...
    nnz([F.RetainInMainText]));



%% 5. Test 3: Effect direction

EffectValues = [-0.025,0,0.025];


[D1,D2] = ndgrid(EffectValues,EffectValues);


Effects = [D1(:),D2(:)];


N = size(Effects,1);


Probabilities = 0.01*ones(N,2);


Family = CreateStats(Effects,Probabilities,Alpha);


% Use a zero magnitude threshold to isolate
% directional consistency.

F = Paper3_ComputeCrossSessionFindings(Family,0);


ExpectedDirection = ...
    sign(Effects(:,1)) == sign(Effects(:,2)) & ...
    Effects(:,1) ~= 0;


assert(isequal( ...
    [F.SameDirection]',ExpectedDirection));


assert(all([F.BothSignificant]));


assert(all([F.BothLargeEnough]));


assert(isequal( ...
    [F.Replicated]',ExpectedDirection));


assert(isequal( ...
    [F.RetainInMainText]',ExpectedDirection));


assert(nnz([F.RetainInMainText]) == 2);


NumDirectionChecks = N;


Passed(3) = true;


fprintf('Test 3 passed: effect direction.\n');

fprintf('  Direction combinations checked: %d\n', ...
    NumDirectionChecks);



%% 6. Test 4: Inclusive magnitude boundaries

Threshold = MinAbsDeltaAUC;


Below = Threshold-eps(Threshold);

Above = Threshold+eps(Threshold);


assert(Below < Threshold);

assert(Above > Threshold);


BoundaryValues = [Below,Threshold,Above];


[B1,B2] = ndgrid(BoundaryValues,BoundaryValues);


PositiveEffects = [B1(:),B2(:)];


Effects = [PositiveEffects;-PositiveEffects];


N = size(Effects,1);


Family = CreateStats( ...
    Effects,0.01*ones(N,2),Alpha);


F = Paper3_ComputeCrossSessionFindings( ...
    Family,Threshold);


Expected1 = abs(Effects(:,1)) >= Threshold;

Expected2 = abs(Effects(:,2)) >= Threshold;


Expected = Expected1 & Expected2;


assert(isequal( ...
    [F.LargeEnough_REST1]',Expected1));


assert(isequal( ...
    [F.LargeEnough_REST2]',Expected2));


assert(isequal( ...
    [F.BothLargeEnough]',Expected));


assert(isequal( ...
    [F.RetainInMainText]',Expected));


assert(all([F.Replicated]));


assert(nnz([F.RetainInMainText]) == 8);


NumMagnitudeChecks = N;


Passed(4) = true;


fprintf('Test 4 passed: inclusive magnitude boundaries.\n');

fprintf('  Boundary combinations checked: %d\n', ...
    NumMagnitudeChecks);

fprintf('  Immediately below: %.17g\n',Below);

fprintf('  Exact threshold: %.17g\n',Threshold);

fprintf('  Immediately above: %.17g\n',Above);

fprintf('  Retained findings: %d\n', ...
    nnz([F.RetainInMainText]));



%% 7. Test 5: Strict significance boundaries

Below = Alpha-eps(Alpha);

Above = Alpha+eps(Alpha);


BoundaryValues = [Below,Alpha,Above];


[P1,P2] = ndgrid(BoundaryValues,BoundaryValues);


Probabilities = [P1(:),P2(:)];


N = size(Probabilities,1);


Effects = repmat([0.025,0.018],N,1);


Family = CreateStats(Effects,Probabilities,Alpha);


F = Paper3_ComputeCrossSessionFindings( ...
    Family,MinAbsDeltaAUC);


Expected1 = Probabilities(:,1) < Alpha;

Expected2 = Probabilities(:,2) < Alpha;


Expected = Expected1 & Expected2;


assert(isequal( ...
    [F.Significant_REST1]',Expected1));


assert(isequal( ...
    [F.Significant_REST2]',Expected2));


assert(isequal( ...
    [F.BothSignificant]',Expected));


assert(isequal( ...
    [F.Replicated]',Expected));


assert(isequal( ...
    [F.RetainInMainText]',Expected));


assert(nnz([F.RetainInMainText]) == 1);


NumSignificanceChecks = N;



%% 7.1. Raw versus adjusted probabilities

% Both raw probabilities are significant, but
% neither Holm-adjusted probability is significant.

Family = CreateStats( ...
    [0.025,0.018],[0.06,0.08],Alpha);


assert(all(Family.P < Alpha));


F = Paper3_ComputeCrossSessionFindings(Family);


assert(~F.BothSignificant);

assert(F.SameDirection);

assert(F.BothLargeEnough);

assert(~F.RetainInMainText);


NumSignificanceChecks = NumSignificanceChecks+1;


Passed(5) = true;


fprintf('Test 5 passed: strict significance boundaries.\n');

fprintf('  Significance checks: %d\n', ...
    NumSignificanceChecks);



%% 8. Test 6: Hypothesis ordering invariance

N = 24;


Effects = 0.025*randn(Stream,N,2);


Probabilities = 0.10*rand(Stream,N,2);


Family = CreateStats(Effects,Probabilities,Alpha);


Reference = Paper3_ComputeCrossSessionFindings( ...
    Family,MinAbsDeltaAUC);


NumPermutations = 100;


for p = 1:NumPermutations

    Order = randperm(Stream,2*N);


    Permuted = ReorderStats(Family,Order);


    F = Paper3_ComputeCrossSessionFindings( ...
        Permuted,MinAbsDeltaAUC);


    assert(numel(F) == N);


    FirstAppearance = zeros(N,1);


    for f = 1:N

        Match = strcmp( ...
            {Reference.Comparison}, ...
            F(f).Comparison) & ...
            strcmp( ...
            {Reference.Direction}, ...
            F(f).Direction);


        assert(nnz(Match) == 1);


        Expected = Reference(Match);


        % Indices must refer to the current
        % hypothesis ordering.

        i = F(f).Index_REST1;

        j = F(f).Index_REST2;


        assert(Order(i) == Expected.Index_REST1);

        assert(Order(j) == Expected.Index_REST2);


        FirstAppearance(f) = min(i,j);


        % All other fields must remain identical.

        Observed = F(f);


        Observed.Index_REST1 = ...
            Expected.Index_REST1;

        Observed.Index_REST2 = ...
            Expected.Index_REST2;


        assert(isequaln(Observed,Expected));


        NumOrderingChecks = ...
            NumOrderingChecks+1;
    end


    assert(all(diff(FirstAppearance) > 0), ...
        'Incorrect order of first appearance.');
end


Passed(6) = true;


fprintf('Test 6 passed: hypothesis ordering invariance.\n');

fprintf('  Random permutations: %d\n', ...
    NumPermutations);

fprintf('  Restored findings checked: %d\n', ...
    NumOrderingChecks);



%% 9. Test 7: Scientific comparison matching

Effects = [ ...
     0.025, 0.018; ...
    -0.030,-0.020; ...
     0.005, 0.008; ...
     0.025,-0.018; ...
     0.040, 0.030; ...
    -0.020,-0.015];


Probabilities = [ ...
    0.01,0.02; ...
    0.01,0.02; ...
    0.01,0.02; ...
    0.01,0.02; ...
    0.01,0.08; ...
    0.01,0.02];


Family = CreateStats(Effects,Probabilities,Alpha);


Directions = {'low','high','joint'};


for f = 1:6

    Comparison = sprintf( ...
        'Comparison_%03d',ceil(f/3));


    Direction = Directions{mod(f-1,3)+1};


    Indices = 2*f-1:2*f;


    for c = Indices

        Family.Results(c).Comparison = Comparison;

        Family.Results(c).Direction = Direction;
    end
end


% Deliberately separate session-specific hypotheses.

Order = [2:2:12,1:2:12];


Family = ReorderStats(Family,Order);


F = Paper3_ComputeCrossSessionFindings(Family);


assert(numel(F) == 6);


for f = 1:6

    ExpectedComparison = sprintf( ...
        'Comparison_%03d',ceil(f/3));


    ExpectedDirection = ...
        Directions{mod(f-1,3)+1};


    assert(strcmp( ...
        F(f).Comparison,ExpectedComparison));


    assert(strcmp( ...
        F(f).Direction,ExpectedDirection));


    assert(F(f).DeltaAUC_REST1 == Effects(f,1));

    assert(F(f).DeltaAUC_REST2 == Effects(f,2));


    assert(F(f).PHolm_REST1 == ...
        Probabilities(f,1));


    assert(F(f).PHolm_REST2 == ...
        Probabilities(f,2));


    NumMatchingChecks = NumMatchingChecks+1;
end


ExpectedRetained = logical([1;1;0;0;0;1]);


assert(isequal( ...
    [F.RetainInMainText]',ExpectedRetained));


Passed(7) = true;


fprintf('Test 7 passed: scientific comparison matching.\n');

fprintf('  Scientific comparisons: 2\n');

fprintf('  Filtering directions: 3\n');

fprintf('  Matched findings: %d\n',NumMatchingChecks);



%% 10. Test 8: Custom reporting thresholds

AlphaValues = [0.01,0.025,0.05,0.10,0.20];


MagnitudeValues = [0,0.005,0.01,0.02,0.05];


N = 40;


Effects = 0.03*randn(Stream,N,2);


Probabilities = 0.15*rand(Stream,N,2);


for a = 1:numel(AlphaValues)

    CurrentAlpha = AlphaValues(a);


    Family = CreateStats( ...
        Effects,Probabilities,CurrentAlpha);


    for m = 1:numel(MagnitudeValues)

        Threshold = MagnitudeValues(m);


        F = Paper3_ComputeCrossSessionFindings( ...
            Family,Threshold);


        ExpectedSignificant = ...
            all(Probabilities < CurrentAlpha,2);


        ExpectedDirection = ...
            sign(Effects(:,1)) == ...
            sign(Effects(:,2)) & ...
            Effects(:,1) ~= 0;


        ExpectedMagnitude = ...
            all(abs(Effects) >= Threshold,2);


        ExpectedReplicated = ...
            ExpectedSignificant & ExpectedDirection;


        ExpectedRetained = ...
            ExpectedReplicated & ExpectedMagnitude;


        assert(isequal( ...
            [F.BothSignificant]', ...
            ExpectedSignificant));


        assert(isequal( ...
            [F.SameDirection]', ...
            ExpectedDirection));


        assert(isequal( ...
            [F.BothLargeEnough]', ...
            ExpectedMagnitude));


        assert(isequal( ...
            [F.Replicated]', ...
            ExpectedReplicated));


        assert(isequal( ...
            [F.RetainInMainText]', ...
            ExpectedRetained));


        assert(all([F.Alpha] == CurrentAlpha));


        assert(all([F.MinAbsDeltaAUC] == Threshold));


        NumCustomThresholdChecks = ...
            NumCustomThresholdChecks+N;
    end
end


Passed(8) = true;


fprintf('Test 8 passed: custom reporting thresholds.\n');

fprintf('  Significance thresholds: %d\n', ...
    numel(AlphaValues));

fprintf('  Magnitude thresholds: %d\n', ...
    numel(MagnitudeValues));

fprintf('  Reporting decisions checked: %d\n', ...
    NumCustomThresholdChecks);



%% 11. Test 9: Invalid session matching

Family = CreateStats( ...
    [0.025,0.018;0.030,0.020], ...
    [0.01,0.02;0.01,0.02],Alpha);


Cases = cell(0,3);


% A single missing session result produces an
% odd number of statistical hypotheses.

Bad = ReorderStats(Family,[1,2,3]);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Missing session hypothesis', ...
    'Expected an even number'};


% Both hypotheses assigned to REST1.

Bad = Family;

Bad.Results(2).Session = 'REST1';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Duplicated REST1 hypothesis', ...
    'Expected exactly one REST1 and one REST2'};


% Both hypotheses assigned to REST2.

Bad = Family;

Bad.Results(1).Session = 'REST2';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Duplicated REST2 hypothesis', ...
    'Expected exactly one REST1 and one REST2'};


% Same comparison, but incompatible directions.

Bad = Family;

Bad.Results(2).Direction = 'high';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Missing matching filtering direction', ...
    'Expected exactly one REST1 and one REST2'};


% Same direction, but incompatible comparisons.

Bad = Family;

Bad.Results(2).Comparison = 'OtherComparison';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Missing matching scientific comparison', ...
    'Expected exactly one REST1 and one REST2'};


% Two pairs share the same scientific identifiers.

Bad = Family;


for c = 3:4

    Bad.Results(c).Comparison = ...
        Bad.Results(1).Comparison;
end


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Duplicated scientific comparison pair', ...
    'Expected exactly one REST1 and one REST2'};


Count = RunRejectionCases(Cases);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(9) = true;


fprintf('Test 9 passed: invalid session matching.\n');

fprintf('  Invalid matching cases rejected: %d\n',Count);



%% 12. Test 10: Spectral support compatibility

SpectralGrids = { ...
    (0.025:0.025:1)', ...
    X, ...
    X(1:end-1), ...
    [0.10;0.20;0.35;0.70;1], ...
    [0.25;0.75]};


N = numel(SpectralGrids);


Family = CreateStats( ...
    repmat([0.025,0.018],N,1), ...
    repmat([0.01,0.02],N,1),Alpha);


for f = 1:N

    Family.Results(2*f-1).X = ...
        SpectralGrids{f};


    Family.Results(2*f).X = ...
        SpectralGrids{f};
end


F = Paper3_ComputeCrossSessionFindings(Family);


assert(numel(F) == N);

assert(all([F.RetainInMainText]));


NumSpectralChecks = N;


% Row versus column orientation is immaterial.

for f = 1:N

    Family.Results(2*f).X = ...
        SpectralGrids{f}';
end


F = Paper3_ComputeCrossSessionFindings(Family);


assert(numel(F) == N);

assert(all([F.RetainInMainText]));


NumSpectralChecks = NumSpectralChecks+N;



%% 12.1. Incompatible spectral support

Family = CreateStats( ...
    [0.025,0.018],[0.01,0.02],Alpha);


Cases = cell(0,3);


Bad = Family;

Bad.Results(2).X = X(1:end-1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Different integration intervals', ...
    'Incompatible spectral integration support'};


Bad = Family;

Bad.Results(2).X(2) = ...
    mean(Bad.Results(2).X(2:3));


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Different interior integration coordinate', ...
    'Incompatible spectral integration support'};


Bad = Family;

Bad.Results(2).X(2) = ...
    Bad.Results(2).X(1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Repeated integration coordinate', ...
    'Invalid spectral integration coordinates'};


Bad = Family;

Bad.Results(2).X = flip(X);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Decreasing integration coordinates', ...
    'Invalid spectral integration coordinates'};


Bad = Family;

Bad.Results(2).X = 0.5;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Single integration coordinate', ...
    'Invalid spectral integration coordinates'};


Bad = Family;

Bad.Results(2).X(1) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Nonfinite integration coordinate','finite'};


Count = RunRejectionCases(Cases);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(10) = true;


fprintf('Test 10 passed: spectral support compatibility.\n');

fprintf('  Compatible support checks: %d\n', ...
    NumSpectralChecks);

fprintf('  Invalid support cases rejected: %d\n',Count);



%% 13. Test 11: Paper 3 statistical families

LayerFamilySizes = [28,16,8,20,24,32,48];


M = 100;


Info = struct();


Info.NumSplits = M;

Info.NumTrain = 700*ones(M,1);

Info.NumTest = 175*ones(M,1);


Info.Correction = ...
    1/M+mean(Info.NumTest./Info.NumTrain);


Info.SessionNames = {'REST1','REST2'};

Info.DirectionNames = {'low','high'};



%% 13.1. End-to-end statistical computation

for Layer = 1:7

    NumHypotheses = LayerFamilySizes(Layer);

    NumFindings = NumHypotheses/2;


    if Layer == 1

        CurrentX = (0.025:0.025:1)';

    else

        CurrentX = X;
    end


    Contrasts = CreateContrasts( ...
        CurrentX,M,NumFindings,Layer,Stream);


    % Randomize the hypothesis ordering before
    % statistical computation.

    Order = randperm(Stream,NumHypotheses);


    Contrasts = Contrasts(Order);


    Family = Paper3_ComputeContrastStatistics( ...
        Contrasts,Info,Alpha);


    F = Paper3_ComputeCrossSessionFindings( ...
        Family,MinAbsDeltaAUC);


    assert(Family.NumContrasts == NumHypotheses);


    assert(numel(F) == NumFindings);


    MatchedIndices = [ ...
        [F.Index_REST1], ...
        [F.Index_REST2]];


    assert(isequal( ...
        sort(MatchedIndices),1:NumHypotheses));


    ExpectedEffects = zeros(NumHypotheses,1);


    for c = 1:NumHypotheses

        C = Contrasts(c);


        % Preserve the precision of the original
        % integration before converting the AUCs
        % to double for paired inference.

        AUC_A = trapz(C.X,C.A,1)/ ...
            (C.X(end)-C.X(1));


        AUC_B = trapz(C.X,C.B,1)/ ...
            (C.X(end)-C.X(1));


        ExpectedEffects(c) = mean( ...
            double(AUC_B(:))-double(AUC_A(:)));
    end


    ExpectedPHolm = IndependentHolm(Family.P);


    for f = 1:NumFindings

        i = F(f).Index_REST1;

        j = F(f).Index_REST2;


        ExpectedDelta = ...
            ExpectedEffects([i,j]);


        ExpectedP = ExpectedPHolm([i,j]);


        ObservedDelta = [ ...
            F(f).DeltaAUC_REST1; ...
            F(f).DeltaAUC_REST2];


        ObservedP = [ ...
            F(f).PHolm_REST1; ...
            F(f).PHolm_REST2];


        EffectError = max(abs( ...
            ObservedDelta-ExpectedDelta));


        ProbabilityError = max(abs( ...
            ObservedP-ExpectedP));


        assert(EffectError <= 1e-12);


        assert(ProbabilityError <= 1e-12);


        MaxEffectError = max( ...
            MaxEffectError,EffectError);


        MaxProbabilityError = max( ...
            MaxProbabilityError,ProbabilityError);


        ExpectedSignificant = ...
            all(ExpectedP < Alpha);


        ExpectedDirection = ...
            prod(sign(ExpectedDelta)) == 1;


        ExpectedMagnitude = ...
            all(abs(ExpectedDelta) >= ...
                MinAbsDeltaAUC);


        ExpectedReplicated = ...
            ExpectedSignificant && ExpectedDirection;


        ExpectedRetained = ...
            ExpectedReplicated && ExpectedMagnitude;


        assert(F(f).BothSignificant == ...
            ExpectedSignificant);


        assert(F(f).SameDirection == ...
            ExpectedDirection);


        assert(F(f).BothLargeEnough == ...
            ExpectedMagnitude);


        assert(F(f).Replicated == ...
            ExpectedReplicated);


        assert(F(f).RetainInMainText == ...
            ExpectedRetained);


        assert(strcmp( ...
            Contrasts(i).Session,'REST1'));


        assert(strcmp( ...
            Contrasts(j).Session,'REST2'));


        assert(strcmp( ...
            Contrasts(i).Comparison, ...
            Contrasts(j).Comparison));


        assert(strcmp( ...
            Contrasts(i).Direction, ...
            Contrasts(j).Direction));


        NumEndToEndChecks = ...
            NumEndToEndChecks+1;
    end


    NumPaper3Hypotheses = ...
        NumPaper3Hypotheses+NumHypotheses;


    NumPaper3Findings = ...
        NumPaper3Findings+NumFindings;


    fprintf(['  Layer %d: %d hypotheses, ' ...
        '%d findings, %d retained.\n'], ...
        Layer,NumHypotheses,NumFindings, ...
        nnz([F.RetainInMainText]));
end


assert(NumPaper3Hypotheses == 176);


assert(NumPaper3Findings == 88);


Passed(11) = true;


fprintf('Test 11 passed: Paper 3 statistical families.\n');

fprintf('  Complete statistical families: 7\n');

fprintf('  Statistical hypotheses: %d\n', ...
    NumPaper3Hypotheses);

fprintf('  Matched cross-session findings: %d\n', ...
    NumPaper3Findings);

fprintf('  Maximum effect error: %.12g\n', ...
    MaxEffectError);

fprintf('  Maximum probability error: %.12g\n', ...
    MaxProbabilityError);



%% 14. Test 12: Malformed statistical inputs

Family = CreateStats( ...
    [0.025,0.018],[0.01,0.02],Alpha);


Cases = cell(0,3);



%% 14.1. Statistical family structure

Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(42), ...
    'Nonstructure statistical family', ...
    'Stats must be a scalar structure'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings( ...
        [Family,Family]), ...
    'Nonscalar statistical family', ...
    'Stats must be a scalar structure'};


Fields = { ...
    'NumContrasts','Alpha','CorrectionMethod', ...
    'P','PHolm','Significant','Results'};


for f = 1:numel(Fields)

    Bad = rmfield(Family,Fields{f});


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCrossSessionFindings(Bad), ...
        ['Missing family field ',Fields{f}], ...
        ['Missing field: Stats.',Fields{f}]};
end


Bad = Family;

Bad.CorrectionMethod = 'Bonferroni';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Unexpected correction method', ...
    'Expected Holm-adjusted statistical results'};


Bad = Family;

Bad.NumContrasts = 4;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Incorrect hypothesis count', ...
    'Incorrect statistical result dimensions'};


Bad = Family;

Bad.NumContrasts = 1;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Insufficient hypotheses','>= 2'};



%% 14.2. Family-level statistical consistency

Bad = Family;

Bad.P(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Incorrect raw probability dimensions', ...
    'Incorrect family-level probability dimensions'};


Bad = Family;

Bad.PHolm(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Incorrect adjusted probability dimensions', ...
    'Incorrect family-level probability dimensions'};


Bad = Family;

Bad.Significant(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Incorrect significance dimensions', ...
    'Incorrect family-level probability dimensions'};


Bad = Family;

Bad.Significant = double(Bad.Significant);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Nonlogical significance decisions', ...
    'Invalid family-level significance decisions'};


Bad = Family;

Bad.Significant(1) = ~Bad.Significant(1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Inconsistent family significance decision', ...
    'Inconsistent family-level significance decisions'};


Bad = Family;

Bad.PHolm(1) = Bad.P(1)/2;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Adjusted probability below raw probability', ...
    'Adjusted probabilities cannot be below raw p'};


Fields = {'P','PHolm'};

InvalidValues = {-0.01,1.01,NaN,Inf,0.01+0.01i};


for f = 1:numel(Fields)

    for v = 1:numel(InvalidValues)

        Bad = Family;


        Bad.(Fields{f})(1) = InvalidValues{v};


        Cases(end+1,:) = { ...
            @() Paper3_ComputeCrossSessionFindings(Bad), ...
            sprintf('Invalid %s case %d',Fields{f},v), ...
            ''};
    end
end



%% 14.3. Individual hypothesis metadata

Fields = { ...
    'Name','Comparison','Session','Direction', ...
    'X','Statistics','P','PHolm','Significant'};


for f = 1:numel(Fields)

    Bad = Family;


    Bad.Results = rmfield(Bad.Results,Fields{f});


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCrossSessionFindings(Bad), ...
        ['Missing hypothesis field ',Fields{f}], ...
        ['Missing field: Results.',Fields{f}]};
end


Fields = {'Name','Comparison','Session','Direction'};


for f = 1:numel(Fields)

    Bad = Family;


    Bad.Results(1).(Fields{f}) = '   ';


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCrossSessionFindings(Bad), ...
        ['Empty hypothesis label ',Fields{f}], ...
        'nonempty character vector'};
end


Bad = Family;

Bad.Results(2).Name = Bad.Results(1).Name;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Duplicated hypothesis name', ...
    'Contrast names must be unique'};


Bad = Family;

Bad.Results(1).Session = 'REST3';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Unknown acquisition session', ...
    'Invalid acquisition session'};


Bad = Family;

Bad.Results(1).Direction = 'middle';


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Unknown filtering direction', ...
    'Invalid filtering direction'};



%% 14.4. Individual statistical consistency

Bad = Family;

Bad.Results(1).P = Bad.P(1)+0.001;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Inconsistent individual raw probability', ...
    'Inconsistent contrast raw probability'};


Bad = Family;

Bad.Results(1).PHolm = Bad.PHolm(1)+0.001;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Inconsistent individual adjusted probability', ...
    'Inconsistent contrast adjusted probability'};


Bad = Family;

Bad.Results(1).Significant = ...
    ~Bad.Results(1).Significant;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Inconsistent individual significance decision', ...
    'Inconsistent contrast significance decision'};


Bad = Family;

Bad.Results(1).Significant = 1;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Nonlogical individual significance decision', ...
    'Invalid contrast significance decision'};



%% 14.5. Invalid effect estimates

Bad = Family;

Bad.Results(1).Statistics = 42;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Invalid statistics structure', ...
    'Invalid contrast statistics structure'};


Bad = Family;

Bad.Results(1).Statistics = struct();


Cases(end+1,:) = { ...
    @() Paper3_ComputeCrossSessionFindings(Bad), ...
    'Missing mean paired effect', ...
    'Missing field: Statistics.MeanDifference'};


InvalidEffects = { ...
    NaN,Inf,-Inf,0.01+0.01i,[0.01,0.02],[]};


for v = 1:numel(InvalidEffects)

    Bad = Family;


    Bad.Results(1).Statistics.MeanDifference = ...
        InvalidEffects{v};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCrossSessionFindings(Bad), ...
        sprintf('Invalid effect estimate case %d',v), ...
        ''};
end



%% 14.6. Invalid reporting thresholds

InvalidAlpha = { ...
    0,1,-0.01,1.01,NaN,Inf,[0.01,0.05]};


for a = 1:numel(InvalidAlpha)

    Bad = Family;


    Bad.Alpha = InvalidAlpha{a};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCrossSessionFindings(Bad), ...
        sprintf('Invalid Alpha case %d',a),''};
end


InvalidMagnitude = { ...
    -0.01,NaN,Inf,-Inf, ...
    0.01+0.01i,[0.01,0.02],'invalid'};


for m = 1:numel(InvalidMagnitude)

    Threshold = InvalidMagnitude{m};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCrossSessionFindings( ...
            Family,Threshold), ...
        sprintf('Invalid magnitude threshold case %d',m), ...
        ''};
end



%% 14.7. Execute invalid input tests

Count = RunRejectionCases(Cases);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(12) = true;


fprintf('Test 12 passed: malformed statistical inputs.\n');

fprintf('  Malformed inputs rejected: %d\n',Count);



%% 15. Global validation summary

assert(all(Passed), ...
    'One or more validation tests failed.');


assert(NumRejected == NumExpectedRejected, ...
    'Incorrect invalid-input rejection count.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);

fprintf('Metadata checks: %d\n', ...
    NumMetadataChecks);

fprintf('Reporting criterion combinations: %d\n', ...
    NumCriteriaChecks);

fprintf('Effect direction combinations: %d\n', ...
    NumDirectionChecks);

fprintf('Magnitude boundary checks: %d\n', ...
    NumMagnitudeChecks);

fprintf('Significance boundary checks: %d\n', ...
    NumSignificanceChecks);

fprintf('Hypothesis ordering comparisons: %d\n', ...
    NumOrderingChecks);

fprintf('Scientific comparison matching checks: %d\n', ...
    NumMatchingChecks);

fprintf('Custom threshold decisions: %d\n', ...
    NumCustomThresholdChecks);

fprintf('Spectral support checks: %d\n', ...
    NumSpectralChecks);

fprintf('Paper 3 hypotheses checked: %d\n', ...
    NumPaper3Hypotheses);

fprintf('Paper 3 findings checked: %d\n', ...
    NumPaper3Findings);

fprintf('End-to-end reporting checks: %d\n', ...
    NumEndToEndChecks);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);


fprintf('\nMaximum numerical errors\n');

fprintf('  Mean paired effect: %.12g\n', ...
    MaxEffectError);

fprintf('  Adjusted probability: %.12g\n', ...
    MaxProbabilityError);


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll cross-session finding tests passed.\n');



%% Local functions

function Stats = CreateStats(Effects,PHolm,Alpha)
% Construct synthetic statistical results to isolate
% cross-session reporting logic.
%
% Effects and PHolm have dimensions N x 2, with
% columns corresponding to REST1 and REST2.
%
% Adjusted probabilities are prescribed directly
% rather than generated through Holm correction.



    assert(isequal(size(Effects),size(PHolm)));


    assert(size(Effects,2) == 2);


    N = size(Effects,1);


    Delta = reshape(Effects',[],1);


    Adjusted = reshape(PHolm',[],1);


    Raw = Adjusted/2;


    Significant = Adjusted < Alpha;


    X = unique([5:2:216,216])'/216;


    Template = struct();


    Template.Name = '';

    Template.Comparison = '';

    Template.Session = '';

    Template.Direction = 'low';

    Template.X = X;


    Template.Statistics = struct( ...
        'MeanDifference',NaN);


    Template.P = NaN;

    Template.PHolm = NaN;

    Template.Significant = false;


    Results = repmat(Template,2*N,1);


    Sessions = {'REST1','REST2'};


    for f = 1:N

        Comparison = sprintf( ...
            'Comparison_%03d',f);


        for s = 1:2

            c = 2*(f-1)+s;


            Results(c).Name = sprintf( ...
                '%s_%s_low', ...
                Comparison,Sessions{s});


            Results(c).Comparison = Comparison;

            Results(c).Session = Sessions{s};


            Results(c).Statistics.MeanDifference = ...
                Delta(c);


            Results(c).P = Raw(c);

            Results(c).PHolm = Adjusted(c);


            Results(c).Significant = ...
                Significant(c);
        end
    end


    Stats = struct();


    Stats.NumContrasts = 2*N;

    Stats.Alpha = Alpha;

    Stats.CorrectionMethod = 'Holm';


    Stats.P = Raw;

    Stats.PHolm = Adjusted;

    Stats.Significant = Significant;


    Stats.Results = Results;

end



function Out = ReorderStats(Stats,Order)
% Reorder hypotheses and all corresponding
% family-level statistical vectors.



    Out = Stats;


    Out.NumContrasts = numel(Order);


    Out.Results = Stats.Results(Order);

    Out.Results = Out.Results(:);


    Out.P = Stats.P(Order);

    Out.P = Out.P(:);


    Out.PHolm = Stats.PHolm(Order);

    Out.PHolm = Out.PHolm(:);


    Out.Significant = Stats.Significant(Order);

    Out.Significant = Out.Significant(:);

end



function C = CreateContrasts(X,M,N,Layer,Stream)
% Construct synthetic prediction curve comparisons
% using Paper 3 spectral integration conventions.



    Template = struct();


    Template.Name = '';

    Template.Comparison = '';

    Template.Session = '';

    Template.Direction = '';

    Template.X = [];

    Template.A = [];

    Template.B = [];


    C = repmat(Template,2*N,1);


    Sessions = {'REST1','REST2'};

    Directions = {'low','high'};


    Effects = linspace(-0.04,0.04,N);


    for f = 1:N


        %% 1. Scientific comparison metadata

        Comparison = sprintf( ...
            'Comparison_%03d',ceil(f/2));


        Direction = Directions{mod(f-1,2)+1};


        CurrentX = X(:);


        % Layer 7 joint-feature comparisons use
        % the restricted spectral support.

        if Layer == 7 && f > N/2

            CurrentX = CurrentX(1:end-1);
        end


        NK = numel(CurrentX);



        %% 2. Session-specific performance curves

        for s = 1:2

            c = 2*(f-1)+s;


            C(c).Name = sprintf( ...
                '%s_%s_%s', ...
                Comparison,Sessions{s},Direction);


            C(c).Comparison = Comparison;

            C(c).Session = Sessions{s};

            C(c).Direction = Direction;

            C(c).X = CurrentX;


            Baseline = 0.05+0.10*CurrentX;


            A = Baseline+ ...
                0.01*randn(Stream,NK,M);


            Effect = Effects(f);


            if s == 2

                Effect = 0.8*Effect;


                % Introduce selected cross-session
                % directional inconsistencies.

                if mod(f,5) == 0

                    Effect = -Effect;
                end
            end


            SplitEffects = Effect+ ...
                0.008*randn(Stream,1,M);


            Shape = 0.8+0.4*CurrentX;


            B = A+Shape.*SplitEffects;


            % Preserve the historical native
            % integration precision of Layers 2
            % and 7.

            if ismember(Layer,[2,7])

                A = single(A);

                B = single(B);
            end


            C(c).A = A;

            C(c).B = B;
        end
    end

end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted probabilities
% using a sequential running maximum.



    P = P(:);


    N = numel(P);


    [Sorted,Order] = sort(P,'ascend');


    Adjusted = zeros(N,1);


    RunningMaximum = 0;


    for i = 1:N

        Candidate = (N-i+1)*Sorted(i);


        RunningMaximum = ...
            max(RunningMaximum,Candidate);


        Adjusted(Order(i)) = ...
            min(1,RunningMaximum);
    end

end



function Count = RunRejectionCases(Cases)
% Execute invalid-input cases and verify their
% intended diagnostic messages where specified.



    Count = 0;


    for c = 1:size(Cases,1)

        ExpectFailure( ...
            Cases{c,1}, ...
            Cases{c,2}, ...
            Cases{c,3});


        Count = Count+1;
    end

end



function ExpectFailure(Action,Description,ExpectedMessage)
% Verify rejection of an invalid input.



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