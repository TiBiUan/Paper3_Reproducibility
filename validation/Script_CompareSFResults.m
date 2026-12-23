%% Script_CompareSFResults
%
% Full-cohort numerical comparison of historical and
% reproduced structure-function results.
%
% The reference-ordered Hungarian correction is treated
% separately from ordinary numerical discrepancies.
%
% This script does not modify any result archives.

clear;
clc;

%% 1. Paths and settings

HistoricalRoot = ...
    '/Users/bolton/Desktop/GSP_Paper3/Results/FinalResults';

ReproducedRoot = ...
    '/Users/bolton/Desktop/Paper3_Reproducibility/Results';

Layers = 2:5;

KValues = [5:2:215,216];

S = 875;
R = 216;
NK = numel(KValues);

HistoricalFiles = {...
    'Layer2_Properties.mat',...
    'Layer3_Construction.mat',...
    'Layer4_Affinities.mat',...
    'Layer5_GSOs.mat'};

ContrastFields = {...
    'ContrastedProperties',...
    'ContrastedConstructions',...
    'ContrastedAffinities',...
    'ContrastedGSOs'};

HistoricalConditions = cell(1,4);
ReproducedConditions = cell(1,4);

%% 2. Historical and reproduced condition labels

% Layer 2

HistoricalConditions{1} = {...
    'FiberCount',...
    'MedianLength',...
    'MedianFA',...
    'MedianADC'};

ReproducedConditions{1} = HistoricalConditions{1};

% Layer 3

HistoricalConditions{2} = {...
    'Population AllEdges',...
    'Population Consensus'};

ReproducedConditions{2} = {...
    'AllEdges_AllValues',...
    'ConsensusEdges_AllValues'};

% Layer 4

Kernels = {'Gaussian','Cosine','Spearman'};
Densities = [10,20,30,40];
Sparsifications = {'KNN','MST'};

HistoricalConditions{3} = cell(1,24);
ReproducedConditions{3} = cell(1,24);

c = 0;

for ker = 1:numel(Kernels)

    for d = 1:numel(Densities)

        for st = 1:numel(Sparsifications)

            c = c+1;

            HistoricalConditions{3}{c} = sprintf(...
                '%s%s%d',...
                Kernels{ker},...
                Sparsifications{st},...
                Densities(d));

            ReproducedConditions{3}{c} = sprintf(...
                '%s_%s_%g',...
                lower(Kernels{ker}),...
                lower(Sparsifications{st}),...
                Densities(d)/100);

        end
    end
end

% Layer 5

HistoricalConditions{4} = {...
    'Unnormalized Laplacian',...
    'Adjacency',...
    'Modularity',...
    'Diffusion 0',...
    'Diffusion 0.5',...
    'Diffusion 1'};

ReproducedConditions{4} = {...
    'Laplacian',...
    'Adjacency',...
    'Modularity',...
    'Diffusion_0',...
    'Diffusion_05',...
    'Diffusion_1'};

%% 3. Initialize comparison

Fields = {...
    'ProjectorLow',...
    'ProjectorHigh',...
    'FCSimilarity'};

Comparison = struct();

GlobalDelta = cell(1,numel(Fields));
GlobalHungarianMeanDelta = [];
GlobalHungarianSortedDelta = [];

CompletedLayers = [];

fprintf('Structure-function numerical validation\n');
fprintf('========================================\n');

%% 4. Layer-wise comparisons

for Layer = Layers

    i = Layer-1;

    fprintf('\n========================================\n');
    fprintf('Layer %d\n',Layer);
    fprintf('========================================\n');

    NewFile = fullfile(ReproducedRoot,sprintf(...
        'Paper3_Layer%d_StructureFunction.mat',Layer));

    if ~isfile(NewFile)

        fprintf('Completed archive not yet available.\n');
        fprintf('Skipping Layer %d.\n',Layer);

        continue;

    end

    H = load(fullfile(HistoricalRoot,...
        HistoricalFiles{i}),'FinalResults');

    A = H.FinalResults;

    N = load(NewFile,'Out','Cfg','Metadata');

    B = N.Out;
    M = N.Metadata;

    C = numel(HistoricalConditions{i});

    Key = sprintf('Layer%d',Layer);

    %% 4.1. Metadata and completion checks

    assert(M.Layer == Layer);
    assert(B.Layer == Layer);

    assert(M.NumSubjects == S);
    assert(M.NumRegions == R);

    assert(~M.ValidationMode);

    assert(M.HungarianReferenceOrder);
    assert(B.HungarianReferenceOrder);

    assert(isequal(double(A.SubjectIndices(:)),...
        double(B.SubjectIndices(:))));

    assert(isequal(double(M.SubjectIndices(:)),...
        double(B.SubjectIndices(:))));

    assert(isequal(double(B.RegionIndices(:)),...
        [1:108,136:243]'));

    assert(isequal(B.RegionIndices(:),...
        M.RegionIndices(:)));

    assert(isequal(B.KValues(:),KValues(:)));

    assert(isequal(B.KValuesLow(:),KValues(:)));

    assert(isequal(B.KValuesHigh(:),...
        R-KValues(:)));

    assert(isequal(...
        string(A.(ContrastFields{i})(:)),...
        string(HistoricalConditions{i}(:))));

    assert(isequal(...
        string(B.ConditionNames(:)),...
        string(ReproducedConditions{i}(:))));

    assert(isequal(...
        string(M.Specification.ConditionNames(:)),...
        string(B.ConditionNames(:))));

    assert(isequal(string(A.SessionNames(:)),...
        string(M.SessionNames(:))));

    assert(isequal(string(A.FilterNames(:)),...
        string(M.DirectionNames(:))));

    % Historical spectral sampling is stored in the
    % prediction structures.

    PredictionNames = fieldnames(A.Prediction);

    for p = 1:numel(PredictionNames)

        P = A.Prediction.(PredictionNames{p});

        assert(isequal(P.KValues(:),KValues(:)));

    end

    assert(islogical(B.Completed));
    assert(all(B.Completed(:)));

    if Layer == 3

        assert(numel(B.Completed) == 100);

    else

        assert(numel(B.Completed) == S);

    end

    assert(all(isfinite(B.Runtime(:))));
    assert(all(B.Runtime(:) >= 0));

    fprintf('Metadata and completion checks: PASS\n');

    %% 4.2. Dimensions and missing values

    for f = 1:2

        Field = Fields{f};

        assert(isequal(size(A.(Field)),[S,NK,C]));
        assert(isequal(size(B.(Field)),[S,NK,C]));

    end

    assert(isequal(size(A.HungarianPerHarmonic),...
        [S,R,C]));

    assert(isequal(size(B.HungarianPerHarmonic),...
        [S,R,C]));

    assert(isequal(size(A.FCSimilarity),...
        [S,2,2,NK,C]));

    assert(isequal(size(B.FCSimilarity),...
        [S,2,2,NK,C]));

    ExpectedHighNaN = false(S,NK,C);
    ExpectedHighNaN(:,end,:) = true;

    assert(isequal(isnan(A.ProjectorHigh),...
        ExpectedHighNaN));

    assert(isequal(isnan(B.ProjectorHigh),...
        ExpectedHighNaN));

    assert(all(isfinite(A.ProjectorLow(:))));
    assert(all(isfinite(B.ProjectorLow(:))));

    assert(all(isfinite(A.FCSimilarity(:))));
    assert(all(isfinite(B.FCSimilarity(:))));

    assert(all(isfinite(A.HungarianPerHarmonic(:))));
    assert(all(isfinite(B.HungarianPerHarmonic(:))));

    assert(all(B.NumNonfiniteFC(:) == 0));

    fprintf('Dimensions and missing-value checks: PASS\n');

    %% 4.3. Direct numerical comparisons

    for f = 1:numel(Fields)

        Field = Fields{f};

        fprintf('\n%s\n',Field);

        [Stats,Delta] = CompareArrays(...
            A.(Field),B.(Field));

        Comparison.(Key).(Field) = Stats;

        GlobalDelta{f} = [GlobalDelta{f};Delta];

        PrintStats(Stats);

        % Participant-averaged curves.

        MeanA = mean(A.(Field),1);
        MeanB = mean(B.(Field),1);

        CurveStats = CompareArrays(MeanA,MeanB);

        Comparison.(Key).([Field,'_MeanCurve']) = ...
            CurveStats;

        fprintf('Participant-averaged curves:\n');
        PrintStats(CurveStats);

    end

    %% 4.4. Hungarian correction

    HA = A.HungarianPerHarmonic;
    HB = B.HungarianPerHarmonic;

    fprintf('\nHungarian similarities\n');

    % Direct comparison documents the intentional
    % harmonic-wise indexing change.

    fprintf('Direct comparison (ordering changed):\n');

    DirectStats = CompareArrays(HA,HB);

    Comparison.(Key).HungarianDirect = DirectStats;

    PrintStats(DirectStats);

    % Mean across harmonics is invariant to reordering.
    % This also applies after Layer 3 split aggregation.

    fprintf('\nParticipant-wise harmonic means:\n');

    [MeanStats,MeanDelta] = CompareArrays(...
        mean(HA,2),mean(HB,2));

    Comparison.(Key).HungarianMean = MeanStats;

    GlobalHungarianMeanDelta = ...
        [GlobalHungarianMeanDelta;MeanDelta];

    PrintStats(MeanStats);

    % Sorting is appropriate for participant-wise
    % matching, but not after split-wise aggregation.

    if Layer ~= 3

        fprintf('\nSorted participant-wise overlaps:\n');

        [SortedStats,SortedDelta] = CompareArrays(...
            sort(HA,2),sort(HB,2));

        Comparison.(Key).HungarianSorted = SortedStats;

        GlobalHungarianSortedDelta = ...
            [GlobalHungarianSortedDelta;SortedDelta];

        PrintStats(SortedStats);

    else

        fprintf(['Sorted comparison omitted: '...
            'Layer 3 averages across outer splits.\n']);

    end

    % Harmonic-wise group curves affected by correction.

    fprintf('\nHistorical versus corrected harmonic curves:\n');

    HungarianCurveStats = CompareArrays(...
        mean(HA,1),mean(HB,1));

    Comparison.(Key).HungarianMeanCurve = ...
        HungarianCurveStats;

    PrintStats(HungarianCurveStats);

    %% 4.5. Terminal spectral cutoff

    fprintf('\nTerminal spectral cutoff\n');

    TerminalLow = B.ProjectorLow(:,end,:);

    fprintf('Maximum low projector deviation from 1: %.15e\n',...
        max(abs(TerminalLow(:)-1)));

    assert(max(abs(TerminalLow(:)-1)) < 1e-10);

    assert(all(isnan(B.ProjectorHigh(:,end,:)),...
        'all'));

    fprintf('Undefined terminal high projector: PASS\n');

    TerminalFC = B.FCSimilarity(:,:,:,end,:);

    fprintf('Maximum terminal FC deviation from 1: %.15e\n',...
        max(abs(TerminalFC(:)-1)));

    TerminalDirectionDelta = ...
        B.FCSimilarity(:,:,1,end,:) - ...
        B.FCSimilarity(:,:,2,end,:);

    fprintf('Maximum terminal FC low/high difference: %.15e\n',...
        max(abs(TerminalDirectionDelta(:))));

    assert(all(TerminalDirectionDelta(:) == 0));

    %% 4.6. Similarity ranges

    Tolerance = 1e-10;

    assert(all(B.ProjectorLow(:) >= -Tolerance));
    assert(all(B.ProjectorLow(:) <= 1+Tolerance));

    High = B.ProjectorHigh(isfinite(B.ProjectorHigh));

    assert(all(High >= -Tolerance));
    assert(all(High <= 1+Tolerance));

    assert(all(HB(:) >= -Tolerance));
    assert(all(HB(:) <= 1+Tolerance));

    assert(all(B.FCSimilarity(:) >= -1-Tolerance));
    assert(all(B.FCSimilarity(:) <= 1+Tolerance));

    fprintf('Similarity range checks: PASS\n');

    %% 4.7. Layer 3 appearance counts

    if Layer == 3

        ExpectedCount = zeros(S,1);

        for no = 1:numel(M.Splits.leftout)

            Test = M.Splits.leftout{no};

            if islogical(Test)
                Test = find(Test);
            end

            ExpectedCount(Test) = ...
                ExpectedCount(Test)+1;

        end

        assert(isequal(B.TestAppearanceCount,...
            repmat(ExpectedCount,1,C)));

        assert(all(ExpectedCount > 0));

        fprintf('\nHeld-out participant appearances\n');

        fprintf('Total: %d\n',sum(ExpectedCount));
        fprintf('Minimum: %d\n',min(ExpectedCount));
        fprintf('Mean: %.6f\n',mean(ExpectedCount));
        fprintf('Maximum: %d\n',max(ExpectedCount));

        fprintf('Appearance count validation: PASS\n');

    end

    %% 4.8. Runtime

    fprintf('\nCumulative recorded runtime: %.2f seconds\n',...
        sum(B.Runtime));

    CompletedLayers(end+1) = Layer;

    fprintf('Layer %d comparison completed.\n',Layer);

end

%% 5. Global comparison summary

fprintf('\n========================================\n');
fprintf('Global structure-function summary\n');
fprintf('========================================\n');

fprintf('Compared layers: %s\n',...
    mat2str(CompletedLayers));

TotalDirect = 0;

for f = 1:numel(Fields)

    D = GlobalDelta{f};

    if isempty(D)
        continue;
    end

    fprintf('\n%s\n',Fields{f});

    Stats = SummarizeDelta(D);

    Comparison.Global.(Fields{f}) = Stats;

    PrintStats(Stats);

    TotalDirect = TotalDirect+numel(D);

end

fprintf('\nTotal finite projector/FC comparisons: %d\n',...
    TotalDirect);

if ~isempty(GlobalHungarianMeanDelta)

    fprintf('\nGlobal Hungarian harmonic means\n');

    Stats = SummarizeDelta(GlobalHungarianMeanDelta);

    Comparison.Global.HungarianMean = Stats;

    PrintStats(Stats);

end

if ~isempty(GlobalHungarianSortedDelta)

    fprintf('\nGlobal sorted Hungarian overlaps\n');

    Stats = SummarizeDelta(GlobalHungarianSortedDelta);

    Comparison.Global.HungarianSorted = Stats;

    PrintStats(Stats);

end

if isequal(sort(CompletedLayers),2:5)

    assert(numel(GlobalDelta{1}) == 3370500);
    assert(numel(GlobalDelta{2}) == 3339000);
    assert(numel(GlobalDelta{3}) == 13482000);

    assert(numel(GlobalHungarianMeanDelta) == 31500);

    assert(numel(GlobalHungarianSortedDelta) == ...
        6426000);

    fprintf('\nAll expected comparison counts verified.\n');

end

fprintf('\nStructure-function comparison finished.\n');

%% Local functions

function [Stats,Delta] = CompareArrays(A,B)

    assert(isequal(size(A),size(B)));

    A = double(A);
    B = double(B);

    assert(isequal(isnan(A),isnan(B)));
    assert(~any(isinf(A(:))));
    assert(~any(isinf(B(:))));

    Valid = isfinite(A) & isfinite(B);

    Delta = B(Valid)-A(Valid);

    Stats = SummarizeDelta(Delta);

    Stats.NumNaN = nnz(isnan(A));

end

function Stats = SummarizeDelta(Delta)

    Delta = Delta(:);

    Stats = struct();

    Stats.N = numel(Delta);
    Stats.Exact = nnz(Delta == 0);

    Stats.MeanAbs = mean(abs(Delta));
    Stats.MaxAbs = max(abs(Delta));
    Stats.RMSE = sqrt(mean(Delta.^2));

    Stats.Above1e8 = nnz(abs(Delta) > 1e-8);
    Stats.Above1e6 = nnz(abs(Delta) > 1e-6);
    Stats.Above1e4 = nnz(abs(Delta) > 1e-4);

end

function PrintStats(Stats)

    fprintf('Comparisons: %d\n',Stats.N);

    fprintf('Exact matches: %d\n',Stats.Exact);

    fprintf('Mean absolute difference: %.15e\n',...
        Stats.MeanAbs);

    fprintf('Maximum absolute difference: %.15e\n',...
        Stats.MaxAbs);

    fprintf('RMSE: %.15e\n',Stats.RMSE);

    fprintf('Absolute differences > 1e-8: %d\n',...
        Stats.Above1e8);

    fprintf('Absolute differences > 1e-6: %d\n',...
        Stats.Above1e6);

    fprintf('Absolute differences > 1e-4: %d\n',...
        Stats.Above1e4);

    if isfield(Stats,'NumNaN')

        fprintf('Matching NaN entries: %d\n',...
            Stats.NumNaN);

    end

end
