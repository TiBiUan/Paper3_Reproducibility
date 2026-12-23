%% Validate_StatisticsIntegrated
%
% Description
% -----------
% Validate Paper3_StatisticsIntegrated using controlled
% synthetic statistical outputs and independently
% reconstructed reference quantities.
%
% The validation addresses:
%
%   1. Output structure and metadata.
%   2. Historical integrated configuration inventory.
%   3. Historical extended behavioral inventory.
%   4. Participant identities and individual tables.
%   5. Similarity-to-dissimilarity transformation.
%   6. Structural descriptor identification.
%   7. Functional descriptor identification.
%   8. Affinity kernel aggregation.
%   9. Participant-first aggregation.
%  10. Independent descriptive statistics.
%  11. Behavioral contrast identity mapping.
%  12. Statistical inference inheritance.
%  13. Cross-session reporting decisions.
%  14. Structural session independence.
%  15. Integrated and extended forest agreement.
%  16. Missing participant coverage.
%  17. Input ordering invariance.
%  18. Numerical precision and boundaries.
%  19. Invalid inputs and metadata.
%  20. Optional empirical verification.
%
% Dependencies
% ------------
%   Paper3_StatisticsIntegrated
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   GSPTB_ComputeResamplingCorrection
%   GSPTB_CorrectedResampledTTest
%   GSPTB_HolmCorrection
%
% See also
% --------
%   Paper3_StatisticsIntegrated
%   Paper3_SummarizeStructureFunction
%   Validate_SummarizeStructureFunction



%% 1. Initialization

clear;
clc;

TotalTimer = tic;

ScriptPath = mfilename('fullpath');

Root = fileparts(fileparts(ScriptPath));

addpath(genpath(fullfile(Root,'src')));

ValidationOpts = struct();

ValidationOpts.NumSubjects = 60;

ValidationOpts.NumSplits = 100;

ValidationOpts.Seed = 271828;

ValidationOpts.Tolerance = 1e-12;

ValidationOpts.Alpha = 0.05;

ValidationOpts.MinAbsDeltaAUC = 0.01;

% Optional empirical input:
%
% MAT file containing:
%   LayerStats             : seven-element cell vector
%   StructureFunctionStats : four-element cell vector
%
% These must be actual upstream statistical outputs.

ValidationOpts.EmpiricalInputFile = '';

% Optional historical CSV files.
%
% Numerical agreement is not required because the
% revised statistical conventions differ intentionally.

ValidationOpts.HistoricalIntegratedCSV = '';

ValidationOpts.HistoricalExtendedCSV = '';

S = ValidationOpts.NumSubjects;

M = ValidationOpts.NumSplits;

Tol = ValidationOpts.Tolerance;

Stream = RandStream('mt19937ar', ...
    'Seed',ValidationOpts.Seed);

Descriptions = [ ...
    "Output structure and metadata"; ...
    "Historical integrated configuration inventory"; ...
    "Historical extended behavioral inventory"; ...
    "Participant identities and individual tables"; ...
    "Similarity-to-dissimilarity transformation"; ...
    "Structural descriptor identification"; ...
    "Functional descriptor and session identification"; ...
    "Independent affinity kernel aggregation"; ...
    "Participant-first versus pooled aggregation"; ...
    "Independent mean and quartile reconstruction"; ...
    "Behavioral contrast identity mapping"; ...
    "Exact inheritance of statistical inference"; ...
    "Cross-session reporting decision inheritance"; ...
    "Structural session independence"; ...
    "Integrated and extended forest agreement"; ...
    "Missing participant and partial affinity coverage"; ...
    "Configuration and hypothesis ordering invariance"; ...
    "Numerical precision and dissimilarity boundaries"; ...
    "Invalid inputs and statistical metadata"; ...
    "Optional empirical and historical verification"];

NumTests = numel(Descriptions);

Report = table( ...
    (1:NumTests)',Descriptions, ...
    false(NumTests,1),false(NumTests,1), ...
    zeros(NumTests,1),zeros(NumTests,1), ...
    'VariableNames',{ ...
    'Test','Description','Executed','Passed', ...
    'NumChecks','MaxError'});

fprintf('Integrated forest validation\n');

fprintf('Participants: %d\n',S);

fprintf('Resampling splits: %d\n',M);

fprintf('Integrated alternatives: 14\n');

fprintf('Extended alternatives: 27\n');

fprintf('Numerical tolerance: %.12g\n\n',Tol);



%% 2. Generate controlled upstream statistics

InitialTimer = tic;

[LayerStats,SFStats,Expected] = ...
    BuildSyntheticStatistics(ValidationOpts,Stream);

Stats = Paper3_StatisticsIntegrated( ...
    LayerStats,SFStats);

InitialTime = toc(InitialTimer);

fprintf('Initial generation and assembly: %.4f seconds\n\n', ...
    InitialTime);



%% 3. Test 01: Output structure and metadata

Checks = 0;

RequiredFields = { ...
    'Metadata','ConfigurationMetadata', ...
    'SubjectIndices','IndividualStructure', ...
    'IndividualFunction','StructuralSummary', ...
    'FunctionalSummary','ForestSummary', ...
    'ExtendedBehaviorForest','Coverage', ...
    'Verification','Resampling','Notes'};

assert(all(isfield(Stats,RequiredFields)));

Checks = Checks+numel(RequiredFields);

ExpectedSizes = [27,28*S,56*S,28,56,56,108];

ActualSizes = [ ...
    height(Stats.ConfigurationMetadata), ...
    height(Stats.IndividualStructure), ...
    height(Stats.IndividualFunction), ...
    height(Stats.StructuralSummary), ...
    height(Stats.FunctionalSummary), ...
    height(Stats.ForestSummary), ...
    height(Stats.ExtendedBehaviorForest)];

assert(isequal(ActualSizes,ExpectedSizes));

Checks = Checks+numel(ExpectedSizes);

Meta = Stats.Metadata;

assert(Meta.FormatVersion == 1);

assert(strcmp(Meta.TargetName,'Cognition'));

assert(strcmp(Meta.PredictionMetric,'R2'));

assert(Meta.NumSubjects == S);

assert(Meta.NumLayers == 7);

assert(Meta.NumIntegratedConfigurations == 14);

assert(Meta.NumExtendedConfigurations == 27);

assert(Meta.NumIntegratedSourceConfigurations == 35);

assert(Meta.NumIntegratedRows == 56);

assert(Meta.NumExtendedRows == 108);

assert(Meta.NumPrimaryHypotheses == 176);

assert(Meta.NumCorrectionFamilies == 7);

assert(isequal(Meta.NumHypothesesByLayer(:), ...
    [28;16;8;20;24;32;48]));

assert(Meta.Alpha == ValidationOpts.Alpha);

assert(Meta.MinAbsDeltaAUC == ...
    ValidationOpts.MinAbsDeltaAUC);

assert(~Meta.InferentialTestsPerformed);

assert(~Meta.HolmCorrectionRecomputed);

assert(~Meta.HistoricalNumericalValuesUsed);

assert(~Meta.ActualPartitionIdentityVerified);

assert(Stats.Verification.Passed);

assert(Stats.Verification.NumParticipantGroupsVerified ...
    == 84);

assert(Stats.Verification.NumBehavioralRowsVerified ...
    == 108);

Checks = Checks+22;

Report = ReportPass(Report,1,Checks,0);



%% 4. Test 02: Historical integrated inventory

T = Stats.ConfigurationMetadata;

I = T(T.IsIntegrated,:);

ExpectedLayers = [ ...
    2;2;2;2;3;3;4;4;4;5;5;5;5;5];

ExpectedSources = [ ...
    "FiberCount"; ...
    "MedianLength"; ...
    "MedianFA"; ...
    "MedianADC"; ...
    "AllEdges_AllValues"; ...
    "ConsensusEdges_AllValues"; ...
    "cosine"; ...
    "gaussian"; ...
    "spearman"; ...
    "Laplacian"; ...
    "Adjacency"; ...
    "Modularity"; ...
    "Diffusion_05"; ...
    "Diffusion_1"];

ExpectedCounts = [ ...
    ones(6,1);8;8;8;ones(5,1)];

assert(isequal(I.Layer,ExpectedLayers));

assert(isequal(I.SourceKey,ExpectedSources));

assert(isequal( ...
    I.NumSourceConfigurations,ExpectedCounts));

assert(sum(I.NumSourceConfigurations) == 35);

assert(~any(contains(I.SourceKey,'Shuffled')));

assert(~any(I.SourceKey == "Diffusion_0"));

assert(all(T.NumSourceConfigurations(~T.IsIntegrated) ...
    == 0));

Checks = 3*14+3+nnz(~T.IsIntegrated);

fprintf('Integrated alternatives verified: %d\n',height(I));

fprintf('Underlying configurations verified: %d\n', ...
    sum(I.NumSourceConfigurations));

Report = ReportPass(Report,2,Checks,0);



%% 5. Test 03: Historical extended inventory

T = Stats.ConfigurationMetadata;

assert(isequal(T.ConfigurationIndex,(1:27)'));

assert(isequal(T.Layer,Expected.ExtendedLayers));

assert(isequal(T.Comparison,Expected.ExtendedComparisons));

assert(numel(unique(T.Comparison)) == 27);

ExpectedLayerCounts = [5;4;2;3;5;4;4];

for L = 1:7

    assert(nnz(T.Layer == L) == ...
        ExpectedLayerCounts(L));
end

E = Stats.ExtendedBehaviorForest;

for c = 1:27

    Current = E(E.ConfigurationIndex == c,:);

    assert(height(Current) == 4);

    assert(isequal(Current.Direction, ...
        ["Low";"Low";"High";"High"]));

    assert(isequal(Current.Session, ...
        ["REST1";"REST2";"REST1";"REST2"]));
end

Checks = 3*27+1+7+3*27;

fprintf('Extended alternatives verified: %d\n',height(T));

fprintf('Extended behavioral rows verified: %d\n',height(E));

Report = ReportPass(Report,3,Checks,0);



%% 6. Test 04: Participant identities and individual tables

Checks = 0;

assert(isequal(Stats.SubjectIndices,Expected.SubjectIndices));

Checks = Checks+S;

for Mode = 1:2

    if Mode == 1

        T = Stats.IndividualStructure;

        Summary = Stats.StructuralSummary;

    else

        T = Stats.IndividualFunction;

        Summary = Stats.FunctionalSummary;
    end

    for r = 1:height(Summary)

        A = Summary(r,:);

        Match = T.ConfigurationIndex == ...
            A.ConfigurationIndex & ...
            T.Direction == A.Direction;

        if Mode == 2

            Match = Match & T.Session == A.Session;
        end

        Current = T(Match,:);

        assert(height(Current) == S);

        assert(isequal(Current.ParticipantIndex,(1:S)'));

        assert(isequal(Current.SubjectIndex, ...
            Expected.SubjectIndices));

        assert(numel(unique(Current.SubjectIndex)) == S);

        assert(all(Current.Layer == A.Layer));

        assert(all(Current.Configuration == ...
            A.Configuration));

        assert(isequal(Current.IsValid, ...
            isfinite(Current.IntegratedDistance)));

        Checks = Checks+5*S+2;
    end
end

assert(~ismember('Session', ...
    Stats.IndividualStructure.Properties.VariableNames));

Checks = Checks+1;

Report = ReportPass(Report,4,Checks,0);



%% 7. Test 05: Similarity-to-dissimilarity transformation

Checks = 0;

MaxError = 0;

% Independently reconstruct normalized trapezoidal
% integration of one minus similarity.

X = [0.025;0.12;0.31;0.64;0.91;1];

for q = 1:100

    Similarity = rand(Stream,numel(X),1);

    SimilarityAUC = IndependentAUC(X,Similarity);

    ExpectedDistance = IndependentAUC( ...
        X,1-Similarity);

    [N,E] = CompareNumeric( ...
        1-SimilarityAUC,ExpectedDistance,Tol);

    Checks = Checks+N;

    MaxError = max(MaxError,E);
end

% Compare every individual value with an independent
% reconstruction from the input scalar descriptors.

[StructureReference,FunctionReference] = ...
    IndependentIndividualValues(SFStats,Expected);

[N,E] = CompareNumeric( ...
    Stats.IndividualStructure.IntegratedDistance, ...
    StructureReference,Tol);

Checks = Checks+N;

MaxError = max(MaxError,E);

[N,E] = CompareNumeric( ...
    Stats.IndividualFunction.IntegratedDistance, ...
    FunctionReference,Tol);

Checks = Checks+N;

MaxError = max(MaxError,E);

Report = ReportPass(Report,5,Checks,MaxError);



%% 8. Test 06: Structural descriptor identification

Checks = 0;

MaxError = 0;

for d = 1:2

    Modified = SFStats;

    Descriptor = d+1;

    for j = 1:4

        Modified{j}.Scalar.ParticipantValues( ...
            :,Descriptor,:) = 0.25+0.15*d;
    end

    A = Paper3_StatisticsIntegrated( ...
        LayerStats,Modified);

    T = A.IndividualStructure;

    Directions = ["Low","High"];

    Match = T.Direction == Directions(d);

    ExpectedValue = 1-(0.25+0.15*d);

    [N,E] = CompareNumeric( ...
        T.IntegratedDistance(Match), ...
        repmat(ExpectedValue,nnz(Match),1),Tol);

    Checks = Checks+N;

    MaxError = max(MaxError,E);

    [N,E] = CompareNumeric( ...
        T.IntegratedDistance(~Match), ...
        Stats.IndividualStructure.IntegratedDistance( ...
        ~Match),Tol);

    Checks = Checks+N;

    MaxError = max(MaxError,E);

    assert(isequaln(A.IndividualFunction, ...
        Stats.IndividualFunction));

    Checks = Checks+height(A.IndividualFunction);
end

fprintf('Low- and high-projector descriptors isolated.\n');

Report = ReportPass(Report,6,Checks,MaxError);



%% 9. Test 07: Functional descriptor identification

Checks = 0;

MaxError = 0;

Directions = ["Low","High"];

Sessions = ["REST1","REST2"];

for s = 1:2

    for d = 1:2

        Modified = SFStats;

        Descriptor = 3+2*(s-1)+d;

        Value = 0.1+0.1*Descriptor;

        for j = 1:4

            Modified{j}.Scalar.ParticipantValues( ...
                :,Descriptor,:) = Value;
        end

        A = Paper3_StatisticsIntegrated( ...
            LayerStats,Modified);

        T = A.IndividualFunction;

        Match = T.Direction == Directions(d) & ...
            T.Session == Sessions(s);

        [N,E] = CompareNumeric( ...
            T.IntegratedDistance(Match), ...
            repmat(1-Value,nnz(Match),1),Tol);

        Checks = Checks+N;

        MaxError = max(MaxError,E);

        [N,E] = CompareNumeric( ...
            T.IntegratedDistance(~Match), ...
            Stats.IndividualFunction.IntegratedDistance( ...
            ~Match),Tol);

        Checks = Checks+N;

        MaxError = max(MaxError,E);

        assert(isequaln(A.IndividualStructure, ...
            Stats.IndividualStructure));

        Checks = Checks+height(A.IndividualStructure);
    end
end

fprintf('All four functional descriptors isolated.\n');

Report = ReportPass(Report,7,Checks,MaxError);



%% 10. Test 08: Independent affinity aggregation

Checks = 0;

MaxError = 0;

Kernels = ["cosine","gaussian","spearman"];

for g = 1:3

    Source = SFStats{3};

    Names = string(Source.ConditionNames(:));

    Indices = find(startsWith(Names,Kernels(g)+"_"));

    assert(numel(Indices) == 8);

    for q = 2:7

        ExpectedDistance = zeros(S,1);

        for i = 1:S

            Total = 0;

            for k = 1:8

                Total = Total+1-double( ...
                    Source.Scalar.ParticipantValues( ...
                    i,q,Indices(k)));
            end

            ExpectedDistance(i) = Total/8;
        end

        c = 11+g;

        if q <= 3

            T = Stats.IndividualStructure;

            Direction = Directions(q-1);

            Match = T.ConfigurationIndex == c & ...
                T.Direction == Direction;

        else

            T = Stats.IndividualFunction;

            d = mod(q-4,2)+1;

            s = floor((q-4)/2)+1;

            Match = T.ConfigurationIndex == c & ...
                T.Direction == Directions(d) & ...
                T.Session == Sessions(s);
        end

        [N,E] = CompareNumeric( ...
            T.IntegratedDistance(Match), ...
            ExpectedDistance,Tol);

        Checks = Checks+N;

        MaxError = max(MaxError,E);

        assert(all(T.NumValidSources(Match) == 8));

        assert(all(T.NumSourceConfigurations(Match) == 8));

        Checks = Checks+2*S;
    end
end

fprintf('Three kernels, eight configurations per kernel.\n');

Report = ReportPass(Report,8,Checks,MaxError);



%% 11. Test 09: Participant-first aggregation

Modified = SFStats;

Names = string(Modified{3}.ConditionNames(:));

Indices = find(startsWith(Names,"cosine_"));

% Each participant has the same kernel-level mean,
% but the constituent configurations differ markedly.

Y = zeros(S,8);

Y(:,1:4) = 0.1;

Y(:,5:8) = 0.9;

Y(2:2:end,:) = Y(2:2:end,end:-1:1);

for k = 1:8

    Modified{3}.Scalar.ParticipantValues( ...
        :,2,Indices(k)) = 1-Y(:,k);
end

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

T = A.StructuralSummary;

Match = T.ConfigurationIndex == 12 & ...
    T.Direction == "Low";

assert(nnz(Match) == 1);

Current = T(Match,:);

ParticipantMean = mean(Y,2);

ParticipantQuartiles = IndependentPercentile( ...
    ParticipantMean,[25,50,75]);

PooledQuartiles = IndependentPercentile( ...
    Y(:),[25,50,75]);

[N,E] = CompareNumeric( ...
    [Current.Q25,Current.Median,Current.Q75], ...
    ParticipantQuartiles,Tol);

assert(abs(Current.Mean-0.5) <= Tol);

assert(abs(Current.Q75-Current.Q25) <= Tol);

assert(PooledQuartiles(3)-PooledQuartiles(1) > 0.5);

fprintf('Participant-first IQR: %.12g\n', ...
    Current.Q75-Current.Q25);

fprintf('Incorrect pooled IQR: %.12g\n', ...
    PooledQuartiles(3)-PooledQuartiles(1));

Report = ReportPass(Report,9,N+4,E);



%% 12. Test 10: Independent mean and quartile reconstruction

Checks = 0;

MaxError = 0;

for Mode = 1:2

    if Mode == 1

        T = Stats.IndividualStructure;

        Summary = Stats.StructuralSummary;

    else

        T = Stats.IndividualFunction;

        Summary = Stats.FunctionalSummary;
    end

    for r = 1:height(Summary)

        A = Summary(r,:);

        Match = T.ConfigurationIndex == ...
            A.ConfigurationIndex & ...
            T.Direction == A.Direction;

        if Mode == 2

            Match = Match & T.Session == A.Session;
        end

        Y = T.IntegratedDistance(Match);

        Y = Y(isfinite(Y));

        Q = IndependentPercentile(Y,[25,50,75]);

        ExpectedValues = [sum(Y)/numel(Y),Q];

        ActualValues = [A.Mean,A.Q25,A.Median,A.Q75];

        [N,E] = CompareNumeric( ...
            ActualValues,ExpectedValues,Tol);

        Checks = Checks+N;

        MaxError = max(MaxError,E);

        assert(A.NumValid == numel(Y));

        assert(A.NumMissing == S-numel(Y));

        assert(A.NumParticipants == S);

        Checks = Checks+3;
    end
end

% Exercise the percentile convention independently
% for odd, even, small and tied samples.

for n = 1:100

    Y = round(20*rand(Stream,n,1))/20;

    P = [0,5,25,50,75,95,100];

    Q = IndependentPercentile(Y,P);

    [N,E] = CompareNumeric(prctile(Y,P),Q,Tol);

    Checks = Checks+N;

    MaxError = max(MaxError,E);
end

fprintf('Independent percentile reconstruction verified.\n');

Report = ReportPass(Report,10,Checks,MaxError);



%% 13. Test 11: Behavioral contrast identity mapping

Checks = 0;

T = Stats.ExtendedBehaviorForest;

for r = 1:height(T)

    A = T(r,:);

    L = A.Layer;

    Tests = LayerStats{L}.Tests.Results;

    Match = strcmp({Tests.Comparison},A.Comparison) & ...
        strcmp({Tests.Direction},lower(A.Direction)) & ...
        strcmp({Tests.Session},A.Session);

    assert(nnz(Match) == 1);

    h = find(Match);

    assert(A.SourceTestIndex == h);

    assert(A.SourceTestName == string(Tests(h).Name));

    assert(A.Comparison == ...
        Expected.ExtendedComparisons( ...
        A.ConfigurationIndex));

    assert(A.NumFamilyHypotheses == numel(Tests));

    Checks = Checks+5;
end

fprintf('Behavioral hypothesis identities verified: %d\n', ...
    height(T));

Report = ReportPass(Report,11,Checks,0);



%% 14. Test 12: Statistical inference inheritance

Checks = 0;

MaxError = 0;

T = Stats.ExtendedBehaviorForest;

for r = 1:height(T)

    A = T(r,:);

    R = LayerStats{A.Layer}.Tests.Results( ...
        A.SourceTestIndex);

    B = R.Statistics;

    ExpectedValues = [ ...
        B.MeanDifference, ...
        B.CI(1),B.CI(2), ...
        R.P,R.PHolm];

    ActualValues = [ ...
        A.DeltaAUC, ...
        A.DeltaAUC_CI_Lower, ...
        A.DeltaAUC_CI_Upper, ...
        A.p,A.pHolm];

    % Exact equality is required because these
    % quantities should be copied, not recomputed.

    [N,E] = CompareNumeric( ...
        ActualValues,ExpectedValues,0);

    Checks = Checks+N;

    MaxError = max(MaxError,E);

    assert(A.SignificantHolm == R.Significant);

    assert(A.Alpha == ValidationOpts.Alpha);

    assert(A.pHolm >= A.p-Tol);

    Checks = Checks+3;
end

% Independently verify that the inherited Holm values
% correspond to complete layer-specific families.

NumSubsetDifferences = 0;

for L = 1:7

    Tests = LayerStats{L}.Tests.Results;

    FullP = [Tests.P]';

    FullHolm = IndependentHolm(FullP);

    [N,E] = CompareNumeric( ...
        [Tests.PHolm]',FullHolm,Tol);

    Checks = Checks+N;

    MaxError = max(MaxError,E);

    Match = T.Layer == L;

    SubsetHolm = IndependentHolm(T.p(Match));

    NumSubsetDifferences = NumSubsetDifferences+ ...
        nnz(abs(SubsetHolm-T.pHolm(Match)) > Tol);
end

assert(NumSubsetDifferences > 0);

Checks = Checks+1;

fprintf('Inherited inference verified without modification.\n');

fprintf(['Rows affected by an incorrect subset-only ', ...
    'Holm correction: %d\n'],NumSubsetDifferences);

Report = ReportPass(Report,12,Checks,MaxError);



%% 15. Test 13: Cross-session reporting decisions

Checks = 0;

T = Stats.ExtendedBehaviorForest;

NumReplicated = 0;

NumRetained = 0;

for c = 1:27

    for d = 1:2

        Match = T.ConfigurationIndex == c & ...
            T.Direction == Directions(d);

        A = T(Match,:);

        assert(height(A) == 2);

        assert(isequal(A.Session,["REST1";"REST2"]));

        Significant = A.pHolm < ValidationOpts.Alpha;

        SameDirection = ...
            sign(A.DeltaAUC(1)) == sign(A.DeltaAUC(2)) ...
            && all(A.DeltaAUC ~= 0);

        LargeEnough = all(abs(A.DeltaAUC) >= ...
            ValidationOpts.MinAbsDeltaAUC);

        Replicated = all(Significant) && SameDirection;

        Retained = Replicated && LargeEnough;

        assert(all(A.Replicated == Replicated));

        assert(all(A.BothLargeEnough == LargeEnough));

        assert(all(A.RetainInMainText == Retained));

        F = LayerStats{A.Layer(1)}.CrossSessionFindings;

        f = A.SourceFindingIndex(1);

        assert(all(A.SourceFindingIndex == f));

        assert(F(f).Replicated == Replicated);

        assert(F(f).RetainInMainText == Retained);

        NumReplicated = NumReplicated+Replicated;

        NumRetained = NumRetained+Retained;

        Checks = Checks+11;
    end
end

assert(NumReplicated > 0);

assert(NumRetained > 0);

assert(NumRetained < NumReplicated);

assert(NumReplicated < 54);

Checks = Checks+4;

fprintf('Selected matched findings: 54\n');

fprintf('Replicated findings: %d\n',NumReplicated);

fprintf('Retained findings: %d\n',NumRetained);

Report = ReportPass(Report,13,Checks,0);



%% 16. Test 14: Structural session independence

Checks = 0;

T = Stats.ForestSummary;

Fields = { ...
    'StructuralIntegratedDistance', ...
    'StructuralQ25','StructuralMedian', ...
    'StructuralQ75','StructuralNumValid', ...
    'StructuralNumMissing'};

for c = unique(T.ConfigurationIndex)'

    for d = 1:2

        Match = T.ConfigurationIndex == c & ...
            T.Direction == Directions(d);

        A = T(Match,:);

        assert(height(A) == 2);

        assert(isequaln(A(1,Fields),A(2,Fields)));

        Checks = Checks+numel(Fields)+1;
    end
end

% Change only REST2 functional similarities.

Modified = SFStats;

for j = 1:4

    Modified{j}.Scalar.ParticipantValues(:,6:7,:) = 0.2;
end

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

assert(isequaln(A.IndividualStructure, ...
    Stats.IndividualStructure));

assert(isequaln(A.StructuralSummary, ...
    Stats.StructuralSummary));

assert(isequaln(A.ForestSummary(:,Fields), ...
    Stats.ForestSummary(:,Fields)));

Checks = Checks+height(A.IndividualStructure)+ ...
    height(A.StructuralSummary)+56*numel(Fields);

Report = ReportPass(Report,14,Checks,0);



%% 17. Test 15: Integrated and extended forest agreement

T = Stats.ExtendedBehaviorForest;

F = Stats.ForestSummary;

assert(isequaln(F,T(T.IsIntegrated,:)));

assert(nnz(T.IsIntegrated) == 56);

assert(nnz(~T.IsIntegrated) == 52);

Fields = { ...
    'StructuralIntegratedDistance', ...
    'StructuralQ25','StructuralMedian', ...
    'StructuralQ75','StructuralNumValid', ...
    'StructuralNumMissing', ...
    'FunctionalIntegratedDistance', ...
    'FunctionalQ25','FunctionalMedian', ...
    'FunctionalQ75','FunctionalNumValid', ...
    'FunctionalNumMissing'};

Y = T{~T.IsIntegrated,Fields};

assert(all(isnan(Y(:))));

assert(all(isfinite(F.DeltaAUC)));

assert(all(isfinite(T.DeltaAUC)));

Checks = numel(Y)+height(F)*width(F)+ ...
    height(T)+height(F)+4;

fprintf('Shared integrated and extended rows: 56\n');

fprintf('Behavior-only rows: 52\n');

Report = ReportPass(Report,15,Checks,0);



%% 18. Test 16: Missing participant coverage

Checks = 0;

MaxError = 0;


%% 18.1. Missing Layer 3 participants

Modified = SFStats;

Missing = 1:20;

Modified{2}.Scalar.ParticipantValues(Missing,:,:) = NaN;

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

T = A.IndividualStructure;

Match = T.Layer == 3 & ...
    ismember(T.ParticipantIndex,Missing);

assert(nnz(Match) == 20*2*2);

assert(all(isnan(T.IntegratedDistance(Match))));

assert(all(T.NumValidSources(Match) == 0));

assert(~any(T.IsValid(Match)));

Checks = Checks+3*nnz(Match)+1;

T = A.IndividualFunction;

Match = T.Layer == 3 & ...
    ismember(T.ParticipantIndex,Missing);

assert(nnz(Match) == 20*2*2*2);

assert(all(isnan(T.IntegratedDistance(Match))));

assert(~any(T.IsValid(Match)));

Checks = Checks+2*nnz(Match)+1;

T = A.StructuralSummary;

Match = T.Layer == 3;

assert(all(T.NumValid(Match) == S-20));

assert(all(T.NumMissing(Match) == 20));

T = A.FunctionalSummary;

Match = T.Layer == 3;

assert(all(T.NumValid(Match) == S-20));

assert(all(T.NumMissing(Match) == 20));

Checks = Checks+24;

assert(~A.Coverage.AllStructuralValuesAvailable);

assert(~A.Coverage.AllFunctionalValuesAvailable);

Checks = Checks+2;


%% 18.2. Partial affinity coverage

Modified = SFStats;

Names = string(Modified{3}.ConditionNames(:));

Indices = find(startsWith(Names,"cosine_"));

Modified{3}.Scalar.ParticipantValues(1,2,Indices(1)) ...
    = NaN;

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

T = A.IndividualStructure;

Match = T.ConfigurationIndex == 12 & ...
    T.Direction == "Low" & ...
    T.ParticipantIndex == 1;

assert(nnz(Match) == 1);

assert(isnan(T.IntegratedDistance(Match)));

assert(T.NumValidSources(Match) == 7);

assert(T.NumSourceConfigurations(Match) == 8);

assert(~T.IsValid(Match));

Checks = Checks+5;

[N,E] = CompareNumeric( ...
    T.IntegratedDistance(~Match), ...
    Stats.IndividualStructure.IntegratedDistance( ...
    ~Match),Tol);

Checks = Checks+N;

MaxError = max(MaxError,E);

assert(isequaln(A.IndividualFunction, ...
    Stats.IndividualFunction));

Checks = Checks+height(A.IndividualFunction);

B = A.StructuralSummary;

Match = B.ConfigurationIndex == 12 & ...
    B.Direction == "Low";

assert(B.NumValid(Match) == S-1);

assert(B.NumMissing(Match) == 1);

Checks = Checks+2;


%% 18.3. Entirely missing descriptor

Modified = SFStats;

Modified{1}.Scalar.ParticipantValues(:,2,1) = NaN;

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

T = A.StructuralSummary;

Match = T.ConfigurationIndex == 6 & ...
    T.Direction == "Low";

assert(T.NumValid(Match) == 0);

assert(T.NumMissing(Match) == S);

assert(all(isnan(T{Match, ...
    {'Mean','Q25','Median','Q75'}})));

Checks = Checks+6;

fprintf('Layer 3 coverage: %d/%d participants.\n',S-20,S);

fprintf('Partial affinity coverage: 7/8 rejected.\n');

fprintf('Entirely missing summaries preserved as NaN.\n');

Report = ReportPass(Report,16,Checks,MaxError);



%% 19. Test 17: Input ordering invariance

Checks = 0;

MaxError = 0;

NumPermutations = 20;

for p = 1:NumPermutations

    ModifiedSF = SFStats;

    ModifiedLayers = LayerStats;


    %% 19.1. Permute configuration and descriptor axes

    for j = 1:4

        A = ModifiedSF{j};

        C = A.NumConfigurations;

        P = randperm(Stream,C);

        Q = randperm(Stream,7);

        A.ConditionNames = A.ConditionNames(P);

        A.ConfigurationMetadata = ...
            A.ConfigurationMetadata(P,:);

        A.ConfigurationMetadata.ConfigurationIndex = ...
            (1:C)';

        A.Scalar.DescriptorNames = ...
            A.Scalar.DescriptorNames(Q);

        A.Scalar.ParticipantValues = ...
            A.Scalar.ParticipantValues(:,Q,P);

        ModifiedSF{j} = A;
    end


    %% 19.2. Permute hypothesis and finding order

    for L = 1:7

        A = ModifiedLayers{L};

        N = numel(A.Tests.Results);

        P = randperm(Stream,N);

        A.Tests.Results = A.Tests.Results(P);

        A.Tests.P = A.Tests.P(P);

        A.Tests.PHolm = A.Tests.PHolm(P);

        A.Tests.Significant = A.Tests.Significant(P);

        % Reconstruct the upstream cross-session
        % mapping so that saved indices remain valid.

        A.CrossSessionFindings = ...
            Paper3_ComputeCrossSessionFindings( ...
            A.Tests,A.MinAbsDeltaAUC);

        Q = randperm(Stream, ...
            numel(A.CrossSessionFindings));

        A.CrossSessionFindings = ...
            A.CrossSessionFindings(Q);

        ModifiedLayers{L} = A;
    end

    A = Paper3_StatisticsIntegrated( ...
        ModifiedLayers,ModifiedSF);


    %% 19.3. Compare substantive outputs

    assert(isequaln(A.IndividualStructure, ...
        Stats.IndividualStructure));

    assert(isequaln(A.IndividualFunction, ...
        Stats.IndividualFunction));

    assert(isequaln(A.StructuralSummary, ...
        Stats.StructuralSummary));

    assert(isequaln(A.FunctionalSummary, ...
        Stats.FunctionalSummary));

    Ignore = {'SourceTestIndex','SourceFindingIndex'};

    Actual = removevars(A.ExtendedBehaviorForest,Ignore);

    Reference = removevars( ...
        Stats.ExtendedBehaviorForest,Ignore);

    assert(isequaln(Actual,Reference));

    Checks = Checks+ ...
        height(A.IndividualStructure)* ...
        width(A.IndividualStructure)+ ...
        height(A.IndividualFunction)* ...
        width(A.IndividualFunction)+ ...
        height(A.StructuralSummary)* ...
        width(A.StructuralSummary)+ ...
        height(A.FunctionalSummary)* ...
        width(A.FunctionalSummary)+ ...
        height(Actual)*width(Actual);
end

fprintf('Independent ordering permutations: %d\n', ...
    NumPermutations);

Report = ReportPass(Report,17,Checks,MaxError);



%% 20. Test 18: Numerical precision and boundaries

Checks = 0;

MaxError = 0;


%% 20.1. Single input versus explicit double

SingleSF = SFStats;

DoubleSF = SFStats;

MaxQuantization = 0;

for j = 1:4

    Y = SFStats{j}.Scalar.ParticipantValues;

    SingleSF{j}.Scalar.ParticipantValues = single(Y);

    DoubleSF{j}.Scalar.ParticipantValues = ...
        double(single(Y));

    MaxQuantization = max(MaxQuantization, ...
        max(abs(Y(:)-double(single(Y(:))))));
end

A = Paper3_StatisticsIntegrated(LayerStats,SingleSF);

B = Paper3_StatisticsIntegrated(LayerStats,DoubleSF);

assert(isequaln(A.IndividualStructure, ...
    B.IndividualStructure));

assert(isequaln(A.IndividualFunction, ...
    B.IndividualFunction));

assert(isequaln(A.ForestSummary,B.ForestSummary));

Checks = Checks+ ...
    height(A.IndividualStructure)* ...
    width(A.IndividualStructure)+ ...
    height(A.IndividualFunction)* ...
    width(A.IndividualFunction)+ ...
    height(A.ForestSummary)*width(A.ForestSummary);

MaxDistanceQuantization = max([ ...
    abs(A.IndividualStructure.IntegratedDistance- ...
    Stats.IndividualStructure.IntegratedDistance); ...
    abs(A.IndividualFunction.IntegratedDistance- ...
    Stats.IndividualFunction.IntegratedDistance)]);

assert(MaxDistanceQuantization <= MaxQuantization+Tol);

Checks = Checks+1;


%% 20.2. Exact similarity boundaries

Modified = SFStats;

Modified{1}.Scalar.ParticipantValues(1,2,1) = 0;

Modified{1}.Scalar.ParticipantValues(2,2,1) = 1;

Modified{1}.Scalar.ParticipantValues(1,4,1) = -1;

Modified{1}.Scalar.ParticipantValues(2,4,1) = 1;

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

T = A.IndividualStructure;

Match = T.ConfigurationIndex == 6 & ...
    T.Direction == "Low" & ...
    T.ParticipantIndex <= 2;

[N,E] = CompareNumeric( ...
    T.IntegratedDistance(Match),[1;0],0);

Checks = Checks+N;

MaxError = max(MaxError,E);

T = A.IndividualFunction;

Match = T.ConfigurationIndex == 6 & ...
    T.Direction == "Low" & ...
    T.Session == "REST1" & ...
    T.ParticipantIndex <= 2;

[N,E] = CompareNumeric( ...
    T.IntegratedDistance(Match),[2;0],0);

Checks = Checks+N;

MaxError = max(MaxError,E);


%% 20.3. Numerical deviations are not clipped

Modified = SFStats;

Modified{1}.Scalar.ParticipantValues(1,2,1) = ...
    1+1e-8;

Modified{1}.Scalar.ParticipantValues(1,4,1) = ...
    -1-1e-8;

A = Paper3_StatisticsIntegrated(LayerStats,Modified);

T = A.IndividualStructure;

Match = T.ConfigurationIndex == 6 & ...
    T.Direction == "Low" & ...
    T.ParticipantIndex == 1;

assert(T.IntegratedDistance(Match) < 0);

T = A.IndividualFunction;

Match = T.ConfigurationIndex == 6 & ...
    T.Direction == "Low" & ...
    T.Session == "REST1" & ...
    T.ParticipantIndex == 1;

assert(T.IntegratedDistance(Match) > 2);

Checks = Checks+2;

fprintf('Maximum input quantization: %.12g\n', ...
    MaxQuantization);

fprintf('Maximum distance quantization: %.12g\n', ...
    MaxDistanceQuantization);

fprintf('Single versus explicit double: exact.\n');

fprintf('Structural and functional bounds verified.\n');

Report = ReportPass(Report,18,Checks,MaxError);



%% 21. Test 19: Invalid inputs and metadata

InvalidCases = 0;

RejectedCases = 0;


%% 21.1. Invalid input containers

Cases = { ...
    @() Paper3_StatisticsIntegrated([],SFStats); ...
    @() Paper3_StatisticsIntegrated( ...
        LayerStats(1:6),SFStats); ...
    @() Paper3_StatisticsIntegrated( ...
        LayerStats,SFStats(1:3)); ...
    @() Paper3_StatisticsIntegrated( ...
        LayerStats([2,1,3:7]),SFStats); ...
    @() Paper3_StatisticsIntegrated( ...
        LayerStats,SFStats([2,1,3,4])); ...
    @() Paper3_StatisticsIntegrated(LayerStats,[])};

for k = 1:numel(Cases)

    InvalidCases = InvalidCases+1;

    RejectedCases = RejectedCases+ ...
        ExpectFailure(Cases{k});
end


%% 21.2. Invalid behavioral metadata

for k = 1:20

    A = LayerStats;

    switch k

        case 1

            A{2}.Metadata.Layer = 3;

        case 2

            A{2}.Metadata.FormatVersion = 99;

        case 3

            A{2}.SubjectIndices(1) = -1;

        case 4

            A{2}.SubjectIndices(2) = ...
                A{2}.SubjectIndices(1);

        case 5

            A{2}.SubjectIndices = ...
                A{2}.SubjectIndices(end:-1:1);

        case 6

            A{2}.FactorNames{2} = 'UnknownFactor';

        case 7

            A{2}.SessionNames = {'REST2','REST1'};

        case 8

            A{2}.DirectionNames = {'high','low'};

        case 9

            A{2}.Alpha = 0;

        case 10

            A{2}.MinAbsDeltaAUC = -1;

        case 11

            A{2}.Tests.Results(1) = [];

        case 12

            A{2}.CrossSessionFindings(1) = [];

        case 13

            A{2}.Tests.NumContrasts = 999;

        case 14

            A{2}.Tests.CorrectionMethod = 'None';

        case 15

            A{2}.Tests.NumTrain(1) = ...
                A{2}.Tests.NumTrain(1)+1;

        case 16

            A{2}.Tests.NumTest(1) = ...
                A{2}.Tests.NumTest(1)+1;

        case 17

            A{2}.Tests.Results(2) = ...
                A{2}.Tests.Results(1);

        case 18

            A{2}.CrossSessionFindings(2) = ...
                A{2}.CrossSessionFindings(1);

        case 19

            A{2}.CrossSessionFindings(1).Alpha = 0.1;

        case 20

            A{2} = rmfield(A{2},'Tests');
    end

    InvalidCases = InvalidCases+1;

    RejectedCases = RejectedCases+ExpectFailure( ...
        @() Paper3_StatisticsIntegrated(A,SFStats));
end


%% 21.3. Invalid structure-function metadata

for k = 1:20

    A = SFStats;

    switch k

        case 1

            A{1}.Metadata.Layer = 3;

        case 2

            A{1}.Metadata.FormatVersion = 99;

        case 3

            A{1}.SubjectIndices = ...
                A{1}.SubjectIndices(end:-1:1);

        case 4

            A{1}.NumSubjects = S+1;

        case 5

            A{1}.NumRegions = 274;

        case 6

            A{1}.NumConfigurations = 5;

        case 7

            A{1}.SessionNames = {'REST2','REST1'};

        case 8

            A{1}.DirectionNames = {'high','low'};

        case 9

            A{1}.ConditionNames{2} = ...
                A{1}.ConditionNames{1};

        case 10

            A{1}.ConditionNames{1} = '';

        case 11

            A{1}.ConfigurationMetadata.Layer(1) = 4;

        case 12

            A{1}.ConfigurationMetadata(1,:) = [];

        case 13

            A{1}.Scalar.DescriptorNames{2} = ...
                A{1}.Scalar.DescriptorNames{3};

        case 14

            A{1}.Scalar.ParticipantValues(:,1,:) = [];

        case 15

            A{1}.Scalar.ParticipantValues(1,2,1) = Inf;

        case 16

            A{1}.Scalar.ParticipantValues(1,2,1) = -0.1;

        case 17

            A{1}.Scalar.ParticipantValues(1,4,1) = -1.1;

        case 18

            A{1}.Scalar.ParticipantValues(1,2,1) = 1.1;

        case 19

            A{1}.Metadata.RetainTerminalHighFC = false;

        case 20

            A{1} = rmfield(A{1},'Scalar');
    end

    InvalidCases = InvalidCases+1;

    RejectedCases = RejectedCases+ExpectFailure( ...
        @() Paper3_StatisticsIntegrated(LayerStats,A));
end


%% 21.4. Invalid methodological identities

for k = 1:8

    A = SFStats;

    switch k

        case 1

            A{1}.ConfigurationMetadata.PropertyIndex(1) ...
                = 3;

        case 2

            A{2}.ConfigurationMetadata.PopulationMethod(1) ...
                = 2;

        case 3

            A{3}.ConfigurationMetadata.TargetDensity(1) ...
                = 0.15;

        case 4

            A{3}.ConfigurationMetadata.TargetDensity(1) ...
                = A{3}.ConfigurationMetadata.TargetDensity(3);

        case 5

            A{3}.ConfigurationMetadata.AffinityKernel(1) ...
                = "unknown";

        case 6

            A{3}.ConfigurationMetadata.Sparsification(1) ...
                = "global";

        case 7

            A{4}.ConfigurationMetadata.GraphOperator(1) ...
                = "normalized";

        case 8

            A{4}.ConfigurationMetadata.Alpha(5) = 0.25;
    end

    InvalidCases = InvalidCases+1;

    RejectedCases = RejectedCases+ExpectFailure( ...
        @() Paper3_StatisticsIntegrated(LayerStats,A));
end


%% 21.5. Inconsistent selected statistical results

for k = 1:10

    A = LayerStats;

    h = find(strcmp( ...
        {A{2}.Tests.Results.Comparison}, ...
        'FC_minus_NFD'),1);

    f = find(strcmp( ...
        {A{2}.CrossSessionFindings.Comparison}, ...
        'FC_minus_NFD'),1);

    switch k

        case 1

            A{2}.Tests.Results(h).P = -1;

        case 2

            A{2}.Tests.Results(h).PHolm = 2;

        case 3

            A{2}.Tests.Results(h).Statistics.CI = ...
                [10,11];

        case 4

            A{2}.Tests.Results(h).Statistics.Correction = 0;

        case 5

            A{2}.Tests.Results(h).Significant = ...
                ~A{2}.Tests.Results(h).Significant;

        case 6

            A{2}.CrossSessionFindings(f).DeltaAUC_REST1 = ...
                99;

        case 7

            A{2}.CrossSessionFindings(f).P_REST1 = -1;

        case 8

            A{2}.CrossSessionFindings(f).SameDirection = ...
                ~A{2}.CrossSessionFindings(f).SameDirection;

        case 9

            A{2}.CrossSessionFindings(f).Replicated = ...
                ~A{2}.CrossSessionFindings(f).Replicated;

        case 10

            A{2}.CrossSessionFindings(f).RetainInMainText = ...
                ~A{2}.CrossSessionFindings(f).RetainInMainText;
    end

    InvalidCases = InvalidCases+1;

    RejectedCases = RejectedCases+ExpectFailure( ...
        @() Paper3_StatisticsIntegrated(A,SFStats));
end

assert(RejectedCases == InvalidCases);

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    RejectedCases,InvalidCases);

Report = ReportPass(Report,19,InvalidCases,0);



%% 22. Test 20: Optional empirical verification

NumEmpiricalOutputs = 0;

if ~isempty(ValidationOpts.EmpiricalInputFile)

    assert(isfile(ValidationOpts.EmpiricalInputFile));

    A = load(ValidationOpts.EmpiricalInputFile, ...
        'LayerStats','StructureFunctionStats');

    Empirical = Paper3_StatisticsIntegrated( ...
        A.LayerStats,A.StructureFunctionStats);

    SEmp = numel(Empirical.SubjectIndices);

    assert(height(Empirical.IndividualStructure) == ...
        28*SEmp);

    assert(height(Empirical.IndividualFunction) == ...
        56*SEmp);

    assert(height(Empirical.ForestSummary) == 56);

    assert(height(Empirical.ExtendedBehaviorForest) ...
        == 108);

    assert(Empirical.Verification.Passed);

    [YStructure,YFunction] = ...
        IndependentIndividualValues( ...
        A.StructureFunctionStats,Expected);

    [N1,E1] = CompareNumeric( ...
        Empirical.IndividualStructure.IntegratedDistance, ...
        YStructure,Tol);

    [N2,E2] = CompareNumeric( ...
        Empirical.IndividualFunction.IntegratedDistance, ...
        YFunction,Tol);

    Checks = N1+N2+5;

    MaxError = max(E1,E2);

    T = Empirical.ExtendedBehaviorForest;

    for r = 1:height(T)

        R = A.LayerStats{T.Layer(r)}.Tests.Results( ...
            T.SourceTestIndex(r));

        [N,E] = CompareNumeric( ...
            [T.DeltaAUC(r), ...
            T.DeltaAUC_CI_Lower(r), ...
            T.DeltaAUC_CI_Upper(r), ...
            T.p(r),T.pHolm(r)], ...
            [R.Statistics.MeanDifference, ...
            R.Statistics.CI(:)',R.P,R.PHolm],0);

        Checks = Checks+N;

        MaxError = max(MaxError,E);
    end

    NumEmpiricalOutputs = 11;

    fprintf('Empirical participants: %d\n',SEmp);

    fprintf('Empirical upstream outputs: %d\n', ...
        NumEmpiricalOutputs);

    fprintf('Minimum structural coverage: %d/%d\n', ...
        min(Empirical.StructuralSummary.NumValid),SEmp);

    fprintf('Minimum functional coverage: %d/%d\n', ...
        min(Empirical.FunctionalSummary.NumValid),SEmp);

    if ~isempty(ValidationOpts.HistoricalIntegratedCSV)

        Historical = readtable( ...
            ValidationOpts.HistoricalIntegratedCSV, ...
            'TextType','string');

        assert(height(Historical) == 56);

        fprintf('Historical integrated CSV row count: 56\n');

        Checks = Checks+1;
    end

    if ~isempty(ValidationOpts.HistoricalExtendedCSV)

        Historical = readtable( ...
            ValidationOpts.HistoricalExtendedCSV, ...
            'TextType','string');

        assert(height(Historical) == 108);

        fprintf('Historical extended CSV row count: 108\n');

        Checks = Checks+1;
    end

    Report = ReportPass(Report,20,Checks,MaxError);

else

    fprintf('Optional empirical verification skipped.\n\n');
end



%% 23. Final validation summary

TotalTime = toc(TotalTimer);

NumMandatoryPassed = nnz(Report.Passed(1:19));

NumExecuted = nnz(Report.Executed);

NumPassed = nnz(Report.Passed);

fprintf('\n');

fprintf('=============================================\n');

fprintf('Integrated forest validation summary\n');

fprintf('=============================================\n\n');

disp(Report);

fprintf('Mandatory tests passed: %d/19\n', ...
    NumMandatoryPassed);

fprintf('Executed tests passed: %d/%d\n', ...
    NumPassed,NumExecuted);

fprintf('Skipped tests: %d\n',NumTests-NumExecuted);

fprintf('Total recorded checks: %d\n', ...
    sum(Report.NumChecks));

fprintf('Maximum numerical error: %.12g\n', ...
    max(Report.MaxError));

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    RejectedCases,InvalidCases);

fprintf('Empirical upstream outputs verified: %d\n', ...
    NumEmpiricalOutputs);

fprintf('Initial analysis time: %.4f seconds\n', ...
    InitialTime);

fprintf('Total execution time: %.4f seconds\n', ...
    TotalTime);

assert(NumMandatoryPassed == 19);

assert(NumPassed == NumExecuted);

fprintf('\n');

fprintf('All executed integrated forest validation tests passed.\n');



function [LayerStats,SFStats,Expected] = ...
    BuildSyntheticStatistics(Opts,Stream)
% Construct controlled upstream statistics using
% the actual shared statistical inference utilities.



    %% 1. Common participant and resampling metadata

    S = Opts.NumSubjects;

    M = Opts.NumSplits;

    SubjectIndices = (100001:100000+S)';

    NumTest = 11+mod((1:M)',2);

    NumTrain = S-NumTest;

    [Correction,CorrectionInfo] = ...
        GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest);

    FactorNames = { ...
        'MentalHealth','Cognition', ...
        'ProcessingSpeed','SubstanceUse'};

    SessionNames = {'REST1','REST2'};

    DirectionNames = {'low','high'};

    Info = struct();

    Info.NumSplits = M;

    Info.NumTrain = NumTrain;

    Info.NumTest = NumTest;

    Info.Correction = Correction;

    Info.CorrectionInfo = CorrectionInfo;

    Info.SessionNames = SessionNames;

    Info.DirectionNames = DirectionNames;



    %% 2. Define complete hypothesis families

    Comparisons = cell(7,1);

    Comparisons{1} = { ...
        'Cortex_Scale2_minus_Scale1', ...
        'Cortex_Scale3_minus_Scale2', ...
        'Cortex_Scale4_minus_Scale3', ...
        'SubcortexEffect_Scale1', ...
        'SubcortexEffect_Scale2', ...
        'SubcortexEffect_Scale3', ...
        'SubcortexEffect_Scale4'};

    Comparisons{2} = { ...
        'FC_minus_NFD', ...
        'ML_minus_NFD', ...
        'MFA_minus_NFD', ...
        'MADC_minus_NFD'};

    Comparisons{3} = { ...
        'POP_ALL_minus_IND', ...
        'POP_CONS_minus_IND'};

    Comparisons{4} = { ...
        'Cosine_minus_Raw', ...
        'Gaussian_minus_Raw', ...
        'Spearman_minus_Raw', ...
        'KNN_minus_MST', ...
        'DensityTrend'};

    Comparisons{5} = { ...
        'UnnormL_minus_NormL', ...
        'Adj_minus_NormL', ...
        'Mod_minus_NormL', ...
        'Diff0_minus_NormL', ...
        'Diff05_minus_NormL', ...
        'Diff1_minus_NormL'};

    Comparisons{6} = { ...
        'Heat_Indices_minus_Rectangular_NFD', ...
        'Heat_Power_minus_Rectangular_NFD', ...
        'Regularized_Indices_minus_Rectangular_NFD', ...
        'Regularized_Power_minus_Rectangular_NFD', ...
        'Heat_Power_minus_Heat_Indices', ...
        'Regularized_Power_minus_Regularized_Indices', ...
        'Regularized_Indices_minus_Heat_Indices', ...
        'Regularized_Power_minus_Heat_Power'};

    Comparisons{7} = { ...
        'Cov_off_minus_FC', ...
        'Cov_full_minus_FC', ...
        'Variance_Pearson_minus_FC', ...
        'Variance_Cosine_minus_FC', ...
        'Energy_Pearson_minus_FC', ...
        'Energy_Cosine_minus_FC', ...
        'LogSDI_Pearson_minus_FC', ...
        'LogSDI_Cosine_minus_FC', ...
        'CrossRegional_Pearson_minus_FC', ...
        'CrossRegional_Cosine_minus_FC', ...
        'CrossOff_minus_FC', ...
        'CrossFull_minus_FC'};



    %% 3. Generate statistical contrasts

    LayerStats = cell(7,1);

    for L = 1:7

        Names = Comparisons{L};

        C = numel(Names);

        Contrasts = struct([]);

        h = 0;

        for c = 1:C

            for d = 1:2

                for s = 1:2

                    h = h+1;

                    Base = 0.12+0.02*randn(Stream,M,1);

                    Pattern = mod(c+d+L,6);

                    switch Pattern

                        case 0

                            Effect = 0.025;

                            Noise = 0.002;

                        case 1

                            Effect = -0.025;

                            Noise = 0.002;

                        case 2

                            Effect = 0.005;

                            Noise = 0.0005;

                        case 3

                            Effect = 0.015*(-1)^s;

                            Noise = 0.001;

                        case 4

                            Effect = 0.012;

                            Noise = 0.012;

                        otherwise

                            Effect = 0.001;

                            Noise = 0.015;
                    end

                    % Center the perturbation so the
                    % intended mean effect is controlled.

                    Perturbation = randn(Stream,M,1);

                    Perturbation = Perturbation- ...
                        mean(Perturbation);

                    Delta = Effect+Noise*Perturbation;

                    Contrasts(h).Name = sprintf( ...
                        '%s_%s_%s',Names{c}, ...
                        DirectionNames{d},SessionNames{s});

                    Contrasts(h).Comparison = Names{c};

                    Contrasts(h).Direction = ...
                        DirectionNames{d};

                    Contrasts(h).Session = ...
                        SessionNames{s};

                    Contrasts(h).A = Base;

                    Contrasts(h).B = Base+Delta;

                    Contrasts(h).X = [5;216]/216;
                end
            end
        end

        Tests = Paper3_ComputeAUCContrastStatistics( ...
            Contrasts,Info,Opts.Alpha);

        Findings = Paper3_ComputeCrossSessionFindings( ...
            Tests,Opts.MinAbsDeltaAUC);

        A = struct();

        A.Metadata = struct( ...
            'Layer',L,'FormatVersion',1);

        A.SubjectIndices = SubjectIndices;

        A.FactorNames = FactorNames;

        A.SessionNames = SessionNames;

        A.DirectionNames = DirectionNames;

        A.Alpha = Opts.Alpha;

        A.MinAbsDeltaAUC = Opts.MinAbsDeltaAUC;

        A.Resampling = CorrectionInfo;

        A.Tests = Tests;

        A.CrossSessionFindings = Findings;

        LayerStats{L} = A;
    end



    %% 4. Generate structure-function scalar descriptors

    SFStats = cell(4,1);

    DescriptorNames = { ...
        'HungarianMean', ...
        'ProjectorLowAUC', ...
        'ProjectorHighAUC', ...
        'REST1_Low_FCAUC', ...
        'REST1_High_FCAUC', ...
        'REST2_Low_FCAUC', ...
        'REST2_High_FCAUC'};

    for L = 2:5


        %% 4.1. Define configuration identities

        switch L

            case 2

                Names = { ...
                    'FiberCount','MedianLength', ...
                    'MedianFA','MedianADC'};

            case 3

                Names = { ...
                    'AllEdges_AllValues', ...
                    'ConsensusEdges_AllValues'};

            case 4

                Names = cell(1,24);

                Kernels = {'gaussian','cosine','spearman'};

                Methods = {'knn','mst'};

                Densities = [0.1,0.2,0.3,0.4];

                c = 0;

                for g = 1:3

                    for q = 1:4

                        for m = 1:2

                            c = c+1;

                            Names{c} = sprintf( ...
                                '%s_%s_%g',Kernels{g}, ...
                                Methods{m},Densities(q));
                        end
                    end
                end

            case 5

                Names = { ...
                    'Laplacian','Adjacency','Modularity', ...
                    'Diffusion_0','Diffusion_05', ...
                    'Diffusion_1'};
        end

        C = numel(Names);


        %% 4.2. Construct configuration metadata

        ConfigurationIndex = (1:C)';

        ConditionName = string(Names(:));

        Layer = repmat(L,C,1);

        ReferencePropertyIndex = repmat(3,C,1);

        ReferenceGraphOperator = repmat( ...
            "normalized",C,1);

        PropertyIndex = nan(C,1);

        PopulationMethod = nan(C,1);

        NumDistanceBins = nan(C,1);

        AffinityKernel = strings(C,1);

        Sparsification = strings(C,1);

        TargetDensity = nan(C,1);

        GraphOperator = strings(C,1);

        Alpha = nan(C,1);

        switch L

            case 2

                PropertyIndex = [1;5;6;7];

            case 3

                PopulationMethod = [1;3];

                NumDistanceBins = [20;20];

            case 4

                for c = 1:C

                    Parts = split(ConditionName(c),"_");

                    AffinityKernel(c) = Parts(1);

                    Sparsification(c) = Parts(2);

                    TargetDensity(c) = str2double(Parts(3));
                end

            case 5

                GraphOperator = [ ...
                    "laplacian";"adjacency";"modularity"; ...
                    "diffusion";"diffusion";"diffusion"];

                Alpha = [0;0;0;0;0.5;1];
        end

        ConfigurationMetadata = table( ...
            ConfigurationIndex,ConditionName,Layer, ...
            ReferencePropertyIndex,ReferenceGraphOperator, ...
            PropertyIndex,PopulationMethod,NumDistanceBins, ...
            AffinityKernel,Sparsification,TargetDensity, ...
            GraphOperator,Alpha);


        %% 4.3. Generate distinguishable scalar values

        Y = zeros(S,7,C);

        for c = 1:C

            for q = 1:7

                ParticipantTerm = ...
                    0.15*(1:S)'/S;

                ConfigurationTerm = 0.006*c;

                DescriptorTerm = 0.025*q;

                LayerTerm = 0.02*L;

                Noise = 0.01*rand(Stream,S,1);

                Y(:,q,c) = 0.15+ParticipantTerm+ ...
                    ConfigurationTerm+DescriptorTerm+ ...
                    LayerTerm+Noise;
            end
        end


        %% 4.4. Assemble controlled statistics

        A = struct();

        A.Metadata = struct( ...
            'Layer',L, ...
            'FormatVersion',1, ...
            'RetainTerminalHighFC',true);

        A.SubjectIndices = SubjectIndices;

        A.NumSubjects = S;

        A.NumRegions = 216;

        A.NumConfigurations = C;

        A.ConditionNames = Names;

        A.ConfigurationMetadata = ConfigurationMetadata;

        A.SessionNames = SessionNames;

        A.DirectionNames = DirectionNames;

        A.Scalar = struct();

        A.Scalar.DescriptorNames = DescriptorNames;

        A.Scalar.ParticipantValues = Y;

        SFStats{L-1} = A;
    end



    %% 5. Independent historical selection

    Selected = { ...
        [2,3,5,6,7]; ...
        [1,2,3,4]; ...
        [1,2]; ...
        [1,2,3]; ...
        [1,2,3,5,6]; ...
        [1,2,3,4]; ...
        [1,2,5,6]};

    ExtendedLayers = [];

    ExtendedComparisons = strings(0,1);

    for L = 1:7

        Indices = Selected{L};

        ExtendedLayers = [ExtendedLayers; ...
            repmat(L,numel(Indices),1)];

        Names = string(Comparisons{L}(Indices));

        ExtendedComparisons = [ ...
            ExtendedComparisons;Names(:)];
    end

    Expected = struct();

    Expected.SubjectIndices = SubjectIndices;

    Expected.ExtendedLayers = ExtendedLayers;

    Expected.ExtendedComparisons = ExtendedComparisons;

    Expected.IntegratedLayers = [ ...
        2;2;2;2;3;3;4;4;4;5;5;5;5;5];

    Expected.IntegratedSourceNames = [ ...
        "FiberCount"; ...
        "MedianLength"; ...
        "MedianFA"; ...
        "MedianADC"; ...
        "AllEdges_AllValues"; ...
        "ConsensusEdges_AllValues"; ...
        "cosine"; ...
        "gaussian"; ...
        "spearman"; ...
        "Laplacian"; ...
        "Adjacency"; ...
        "Modularity"; ...
        "Diffusion_05"; ...
        "Diffusion_1"];
end



function [Structure,Function] = ...
    IndependentIndividualValues(SFStats,Expected)
% Independently reconstruct individual dissimilarities
% using scalar loops and source-name matching.
%
% No production aggregation helpers are used.

    S = numel(SFStats{1}.SubjectIndices);

    Structure = nan(28*S,1);

    Function = nan(56*S,1);

    RowS = 0;

    RowF = 0;

    for c = 1:14

        L = Expected.IntegratedLayers(c);

        Key = Expected.IntegratedSourceNames(c);

        A = SFStats{L-1};

        Names = string(A.ConditionNames(:));

        if L == 4

            Indices = find(startsWith(Names,Key+"_"));

            assert(numel(Indices) == 8);

        else

            Indices = find(Names == Key);

            assert(numel(Indices) == 1);
        end

        Descriptors = string(A.Scalar.DescriptorNames(:));

        Y = A.Scalar.ParticipantValues;

        for d = 1:2

            if d == 1

                Name = "ProjectorLowAUC";

            else

                Name = "ProjectorHighAUC";
            end

            q = find(Descriptors == Name);

            assert(numel(q) == 1);

            for i = 1:S

                RowS = RowS+1;

                Structure(RowS) = ...
                    IndependentDistance(Y,i,q,Indices);
            end

            for s = 1:2

                if d == 1

                    Name = sprintf('REST%d_Low_FCAUC',s);

                else

                    Name = sprintf('REST%d_High_FCAUC',s);
                end

                q = find(Descriptors == Name);

                assert(numel(q) == 1);

                for i = 1:S

                    RowF = RowF+1;

                    Function(RowF) = ...
                        IndependentDistance(Y,i,q,Indices);
                end
            end
        end
    end

    assert(RowS == numel(Structure));

    assert(RowF == numel(Function));
end



function D = IndependentDistance(Y,i,q,Indices)
% Compute one participant-level dissimilarity
% independently using scalar accumulation.

    D = 0;

    for k = 1:numel(Indices)

        Value = double(Y(i,q,Indices(k)));

        if ~isfinite(Value)

            D = NaN;

            return;
        end

        D = D+(1-Value);
    end

    D = D/numel(Indices);
end



function AUC = IndependentAUC(X,Y)
% Independently compute normalized trapezoidal AUC.

    X = double(X(:));

    Y = double(Y(:));

    assert(numel(X) == numel(Y));

    Total = 0;

    for k = 1:numel(X)-1

        Width = X(k+1)-X(k);

        Height = (Y(k)+Y(k+1))/2;

        Total = Total+Width*Height;
    end

    AUC = Total/(X(end)-X(1));
end



function Q = IndependentPercentile(Y,P)
% Independently reconstruct the default exact
% midpoint percentile convention used by prctile.
%
% Ordered observations occupy probability positions:
%
%   (i-0.5)/N
%
% Linear interpolation is used between positions,
% with endpoint saturation.

    Y = sort(double(Y(:)));

    N = numel(Y);

    Q = nan(size(P));

    if N == 0

        return;
    end

    for k = 1:numel(P)

        Position = N*P(k)/100+0.5;

        if Position <= 1

            Q(k) = Y(1);

        elseif Position >= N

            Q(k) = Y(N);

        else

            Lower = floor(Position);

            Upper = Lower+1;

            Weight = Position-Lower;

            Q(k) = (1-Weight)*Y(Lower)+ ...
                Weight*Y(Upper);
        end
    end
end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted p-values.

    P = double(P(:));

    N = numel(P);

    [Sorted,Order] = sort(P);

    AdjustedSorted = zeros(N,1);

    Previous = 0;

    for k = 1:N

        Current = (N-k+1)*Sorted(k);

        Previous = max(Previous,Current);

        AdjustedSorted(k) = min(1,Previous);
    end

    Adjusted = zeros(N,1);

    Adjusted(Order) = AdjustedSorted;
end



function [NumChecks,MaxError] = ...
    CompareNumeric(Actual,Expected,Tol)
% Compare numeric values with explicit missingness
% and finite-value checks.

    assert(isequal(size(Actual),size(Expected)), ...
        'Numerical comparison: dimensions differ.');

    Actual = double(Actual);

    Expected = double(Expected);

    assert(isequal(isnan(Actual),isnan(Expected)), ...
        'Numerical comparison: missingness differs.');

    assert(isequal(isinf(Actual),isinf(Expected)), ...
        'Numerical comparison: infinite values differ.');

    Infinite = isinf(Expected);

    assert(all(Actual(Infinite) == Expected(Infinite)));

    Valid = isfinite(Expected);

    if any(Valid(:))

        Error = abs(Actual(Valid)-Expected(Valid));

        MaxError = max(Error);

    else

        MaxError = 0;
    end

    NumChecks = numel(Expected);

    assert(MaxError <= Tol, ...
        ['Numerical comparison failed: maximum ', ...
        'error %.16g exceeds tolerance %.16g.'], ...
        MaxError,Tol);
end



function Rejected = ExpectFailure(Fun)
% Verify that an invalid input is rejected.

    Rejected = false;

    try

        Fun();

    catch

        Rejected = true;
    end

    assert(Rejected,'Invalid input was accepted.');
end



function Report = ReportPass(Report,Test,Checks,MaxError)
% Record and display a successful validation test.

    Report.Executed(Test) = true;

    Report.Passed(Test) = true;

    Report.NumChecks(Test) = Checks;

    Report.MaxError(Test) = MaxError;

    fprintf('Test %02d passed: %s\n', ...
        Test,char(Report.Description(Test)));

    fprintf(' Checks: %d | Maximum error: %.12g\n\n', ...
        Checks,MaxError);
end