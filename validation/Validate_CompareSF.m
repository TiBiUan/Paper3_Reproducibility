%% Validate_CompareSF
%
% Description
% -----------
%   Integration validation of Script_CompareSF, covering
%   the structure-function comparisons of Layers 2-5.
%
%   The migrated analysis is compared against independent
%   reference computations following the historical
%   spectral-cutoff-wise execution organization.
%
%   Historical Hungarian ordering and corrected reference
%   ordering are both evaluated.
%
%   The intentional restoration of terminal high-pass FC
%   similarities is validated separately.
%
%   The validation also examines participant-level
%   aggregation, result metadata, checkpoint recovery,
%   completed archive resumption and rejection of
%   incompatible archives.
%
% Notes
% -----
%   - Reduced cohort of 60 HCP participants.
%   - Lausanne 2018 Scale 3, cortex only.
%   - Five spectral cutoffs.
%   - Five family-aware outer partitions.
%   - Historical layer-specific graph operator conventions.
%   - Exact numerical comparisons, including NaN patterns.
%   - Temporary result archives are removed after successful
%     completion of all validation tests.
%
% Dependencies
% ------------
%   Script_CompareSF
%   GSPTB_CompareStructureFunction_Original
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputePopulationConnectome
%   GSPTB_GetPopulationConnectomeHarmonics
%   GSPTB_ComputeAffinityMatrix
%   GSPTB_SparsifyAffinityMatrix
%   GSPTB_ComputeFilteredFC
%   matchpairs



%% 1. Initialization

clear;
clc;

rng(42,'twister');


TotalTimer = tic;


TestsPassed = 0;

NumTests = 12;


Tolerance = 1e-12;


Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';


ValidationRoot = tempname;

mkdir(ValidationRoot);


HistoricalDirectory = fullfile( ...
    ValidationRoot,'HistoricalCompatible');

CorrectedDirectory = fullfile( ...
    ValidationRoot,'Corrected');

RecoveryDirectory = fullfile( ...
    ValidationRoot,'Recovery');

InvalidDirectory = fullfile( ...
    ValidationRoot,'Invalid');


mkdir(HistoricalDirectory);

mkdir(CorrectedDirectory);

mkdir(RecoveryDirectory);

mkdir(InvalidDirectory);


fprintf('Paper 3 - Structure-function integration validation\n');

fprintf('===================================================\n\n');


fprintf('Temporary validation directory:\n%s\n\n', ...
    ValidationRoot);



%% 2. Test 1 - Initialization and partitions


%% 2.1. Analysis configuration

Cfg = GSPTB_Paper3Config();


Cfg.Data.ToLoad = round(linspace(1,875,60));

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];


Cfg.Prediction.NumOuterSplits = 5;

Cfg.Prediction.NumInnerFolds = 3;


[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);


KValues = [5,54,108,162,216];

Cfg.Filtering.KValues = KValues;


Data = GSPTB_LoadPaper3Data(Cfg,Root);


S = Data.NumSubjects;

R = Data.NumRegions;

NK = numel(KValues);


NumOuter = Cfg.Prediction.NumOuterSplits;

NumInner = Cfg.Prediction.NumInnerFolds;


Threshold = Cfg.Data.ScrubbingThreshold;


assert(S == 60);

assert(R == 216);

assert(NK == 5);


assert(isequal(Geometry.RegionIndices(:), ...
    [1:108,136:243]'));



%% 2.2. Family-aware outer partitions

Splits = CreateReducedOuterSplits( ...
    Data.FamilyKernel,NumOuter);


ExpectedAppearanceCount = zeros(S,1);


for no = 1:NumOuter

    Train = Splits.tt{no};

    Test = Splits.leftout{no};


    assert(numel(Train) == 48);

    assert(numel(Test) == 12);


    assert(isempty(intersect(Train,Test)));


    assert(isequal(sort([Train(:);Test(:)]), ...
        (1:S)'));


    assert(~any( ...
        Data.FamilyKernel(Train,Test),'all'));


    ExpectedAppearanceCount(Test) = ...
        ExpectedAppearanceCount(Test)+1;


    fprintf('Outer split %d: %d training, %d test\n', ...
        no,numel(Train),numel(Test));
end


assert(sum(ExpectedAppearanceCount) == 60);


fprintf('Participants appearing in test sets: %d/%d\n', ...
    nnz(ExpectedAppearanceCount),S);



%% 2.3. Structural connectivity

PropertyIndices = [1,3,5,6,7];


Adj = cell(S,numel(PropertyIndices));


for c = 1:numel(PropertyIndices)

    Current = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyIndices(c));


    Adj(:,c) = cellfun(@double,Current(:), ...
        'UniformOutput',false);
end


ReferenceIndex = find(PropertyIndices == 3);

AdjReference = Adj(:,ReferenceIndex);


clear Current;


TestsPassed = TestsPassed+1;

fprintf('\nTest 1 passed: initialization and partitions.\n');



%% 3. Test 2 - Migrated execution


%% 3.1. Shared execution options

BaseExecutionOpts = struct();


BaseExecutionOpts.Root = Root;

BaseExecutionOpts.ValidationMode = true;

BaseExecutionOpts.Resume = false;


BaseExecutionOpts.Layers = 2:5;

BaseExecutionOpts.ToLoad = Cfg.Data.ToLoad;

BaseExecutionOpts.KValues = KValues;


BaseExecutionOpts.NumOuterSplits = NumOuter;

BaseExecutionOpts.NumInnerFolds = NumInner;

BaseExecutionOpts.Splits = Splits;


% Reduce unnecessary checkpoint writes during complete
% validation executions.
BaseExecutionOpts.CheckpointEvery = 10;



%% 3.2. Historical-compatible migrated execution

ExecutionOpts = BaseExecutionOpts;


ExecutionOpts.DataDirSave = HistoricalDirectory;

ExecutionOpts.HungarianReferenceOrder = false;


CurrentTimer = tic;


RunAnalysis(ExecutionOpts);


HistoricalCompatibleRuntime = toc(CurrentTimer);



%% 3.3. Corrected migrated execution

ExecutionOpts = BaseExecutionOpts;


ExecutionOpts.DataDirSave = CorrectedDirectory;

ExecutionOpts.HungarianReferenceOrder = true;


CurrentTimer = tic;


RunAnalysis(ExecutionOpts);


CorrectedRuntime = toc(CurrentTimer);



%% 3.4. Load the migrated results

Compatible = cell(1,5);

Corrected = cell(1,5);


CompatibleArchives = cell(1,5);

CorrectedArchives = cell(1,5);


for Layer = 2:5

    CompatibleArchives{Layer} = load( ...
        ResultFile(HistoricalDirectory,Layer));


    CorrectedArchives{Layer} = load( ...
        ResultFile(CorrectedDirectory,Layer));


    Compatible{Layer} = ...
        CompatibleArchives{Layer}.Out;


    Corrected{Layer} = ...
        CorrectedArchives{Layer}.Out;


    assert(all(Compatible{Layer}.Completed));

    assert(all(Corrected{Layer}.Completed));


    assert(~Compatible{Layer}.HungarianReferenceOrder);

    assert(Corrected{Layer}.HungarianReferenceOrder);


    assert(~isfile( ...
        CheckpointFile(HistoricalDirectory,Layer)));


    assert(~isfile( ...
        CheckpointFile(CorrectedDirectory,Layer)));
end


TestsPassed = TestsPassed+1;

fprintf('\nTest 2 passed: migrated execution.\n');



%% 4. Independent reference computations


%% 4.1. Initialize reference results and diagnostics

Historical = cell(1,5);

ReferenceOrdered = cell(1,5);


RecoveryState = cell(1,5);


ReferenceRuntime = zeros(1,5);


Diagnostics = cell(1,5);


% Recover participant-wise analyses from a partial prefix.
NumCompletedSubjects = 40;


% Recover the population analysis from three completed
% outer splits.
NumCompletedSplits = 3;



%% 4.2. Reference harmonic bases

UReference = cell(S,1);

UIndividual = cell(S,1);


for s = 1:S

    A = AdjReference{s};


    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,'normalized',0);


    UReference{s} = ...
        GSPTB_ComputeSortedHarmonics(G,Info.Order);


    L = GSPTB_ComputeNormalizedLaplacian(A);


    UIndividual{s} = ...
        GSPTB_ComputeSortedHarmonics(L);
end


clear A G Info L;



%% 5. Test 3 - Historical Layer 2 compatibility

CurrentTimer = tic;


Layer = 2;


C = 4;


Historical{Layer} = EmptyReference(S,R,NK,C);

ReferenceOrdered{Layer} = EmptyReference(S,R,NK,C);


Diagnostics{Layer} = EmptyDiagnostics();


AlternativeIndices = [1,5,6,7];


for s = 1:S

    SubjectTimer = tic;


    UAlt = cell(1,C);


    for c = 1:C

        PropertyPosition = find( ...
            PropertyIndices == AlternativeIndices(c));


        A = Adj{s,PropertyPosition};


        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,'normalized',0);


        UAlt{c} = ...
            GSPTB_ComputeSortedHarmonics(G,Info.Order);
    end


    [Current,Ordered,Diag] = HistoricalComparison( ...
        UReference{s},UAlt,Data,s,KValues,Threshold);


    Historical{Layer} = StoreParticipant( ...
        Historical{Layer},Current,s);


    ReferenceOrdered{Layer} = StoreParticipant( ...
        ReferenceOrdered{Layer},Ordered,s);


    Diagnostics{Layer} = MergeDiagnostics( ...
        Diagnostics{Layer},Diag);


    fprintf('Historical Layer 2: %d/%d, %.2f seconds\n', ...
        s,S,toc(SubjectTimer));
end


ReferenceRuntime(Layer) = toc(CurrentTimer);


% The historical Layer 2 script explicitly removed the
% terminal high-pass FC similarities.
Historical{Layer}.FCSimilarity( ...
    :, :, 2, KValues == R, :) = NaN;


CompareScientificOutputs( ...
    Compatible{Layer},Historical{Layer}, ...
    KValues,R,true,false);


TestsPassed = TestsPassed+1;

fprintf('\nTest 3 passed: historical Layer 2 compatibility.\n');



%% 6. Test 4 - Historical Layer 3 compatibility


%% 6.1. Initialize split-wise accumulators

CurrentTimer = tic;


Layer = 3;

C = 2;


PopulationMethods = [1,3];


HistoricalState = EmptyPopulationState(S,R,NK,C);

OrderedState = EmptyPopulationState(S,R,NK,C);


Diagnostics{Layer} = EmptyDiagnostics();


% Retain individual held-out contributions for an
% independent participant-wise aggregation check.
Contributions = cell(NumOuter,S);

OrderedContributions = cell(NumOuter,S);



%% 6.2. Historical outer-split-wise comparisons

for no = 1:NumOuter

    SplitTimer = tic;


    Train = Splits.tt{no};

    Test = Splits.leftout{no};


    UPopulation = cell(1,C);


    for c = 1:C

        APopulation = ...
            GSPTB_ComputePopulationConnectome( ...
            AdjReference,Train,PopulationMethods(c), ...
            Geometry.RegionDistances, ...
            Geometry.HemiID,20);


        H = GSPTB_GetPopulationConnectomeHarmonics( ...
            APopulation);


        UPopulation{c} = H.U;
    end


    for ii = 1:numel(Test)

        s = Test(ii);


        [Current,Ordered,Diag] = ...
            HistoricalComparison( ...
            UIndividual{s},UPopulation, ...
            Data,s,KValues,Threshold);


        Contributions{no,s} = Current;

        OrderedContributions{no,s} = Ordered;


        HistoricalState = AccumulateHistorical( ...
            HistoricalState,Current,s,KValues,R);


        OrderedState = AccumulateHistorical( ...
            OrderedState,Ordered,s,KValues,R);


        Diagnostics{Layer} = MergeDiagnostics( ...
            Diagnostics{Layer},Diag);


        fprintf(['Historical Layer 3: split %d/%d, ' ...
                 'subject %d/%d\n'], ...
            no,NumOuter,ii,numel(Test));
    end


    % Preserve the corrected partial accumulation state
    % for the subsequent checkpoint recovery test.
    if no == NumCompletedSplits

        RecoveryState{Layer} = OrderedState;
    end


    fprintf('Historical split completed in %.2f seconds\n', ...
        toc(SplitTimer));
end



%% 6.3. Finalize historical and corrected references

Historical{Layer} = FinalizePopulationReference( ...
    HistoricalState,KValues,R);


ReferenceOrdered{Layer} = FinalizePopulationReference( ...
    OrderedState,KValues,R);


ReferenceRuntime(Layer) = toc(CurrentTimer);


CompareScientificOutputs( ...
    Compatible{Layer},Historical{Layer}, ...
    KValues,R,false,false);


assert(isequal( ...
    Compatible{Layer}.TestAppearanceCount, ...
    Historical{Layer}.TestAppearanceCount));


TestsPassed = TestsPassed+1;

fprintf('\nTest 4 passed: historical Layer 3 compatibility.\n');



%% 7. Test 5 - Historical Layer 4 compatibility

CurrentTimer = tic;


Layer = 4;


KernelNames = {'gaussian','cosine','spearman'};

DensityLevels = [0.1,0.2,0.3,0.4];

SparsificationTypes = {'knn','mst'};


C = 24;


Historical{Layer} = EmptyReference(S,R,NK,C);

ReferenceOrdered{Layer} = EmptyReference(S,R,NK,C);


Diagnostics{Layer} = EmptyDiagnostics();


for s = 1:S

    SubjectTimer = tic;


    A = AdjReference{s};


    UAlt = cell(1,C);


    c = 1;


    for ker = 1:numel(KernelNames)

        Aff = GSPTB_ComputeAffinityMatrix( ...
            A,KernelNames{ker});


        for d = 1:numel(DensityLevels)

            for st = 1:numel(SparsificationTypes)

                AAlternative = ...
                    GSPTB_SparsifyAffinityMatrix( ...
                    Aff,DensityLevels(d), ...
                    SparsificationTypes{st});


                [G,Info] = GSPTB_ComputeGraphOperator( ...
                    AAlternative,'normalized',0);


                UAlt{c} = ...
                    GSPTB_ComputeSortedHarmonics( ...
                    G,Info.Order);


                c = c+1;
            end
        end
    end


    assert(c == C+1);


    [Current,Ordered,Diag] = HistoricalComparison( ...
        UReference{s},UAlt,Data,s,KValues,Threshold);


    Historical{Layer} = StoreParticipant( ...
        Historical{Layer},Current,s);


    ReferenceOrdered{Layer} = StoreParticipant( ...
        ReferenceOrdered{Layer},Ordered,s);


    Diagnostics{Layer} = MergeDiagnostics( ...
        Diagnostics{Layer},Diag);


    fprintf('Historical Layer 4: %d/%d, %.2f seconds\n', ...
        s,S,toc(SubjectTimer));
end


ReferenceRuntime(Layer) = toc(CurrentTimer);


CompareScientificOutputs( ...
    Compatible{Layer},Historical{Layer}, ...
    KValues,R,false,false);


TestsPassed = TestsPassed+1;

fprintf('\nTest 5 passed: historical Layer 4 compatibility.\n');



%% 8. Test 6 - Historical Layer 5 compatibility

CurrentTimer = tic;


Layer = 5;


GSONames = {'laplacian','adjacency','modularity', ...
            'diffusion','diffusion','diffusion'};


AlphaLevels = [0,0,0,0,0.5,1];


C = numel(GSONames);


Historical{Layer} = EmptyReference(S,R,NK,C);

ReferenceOrdered{Layer} = EmptyReference(S,R,NK,C);


Diagnostics{Layer} = EmptyDiagnostics();


for s = 1:S

    SubjectTimer = tic;


    A = AdjReference{s};


    UAlt = cell(1,C);


    for c = 1:C

        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,GSONames{c},AlphaLevels(c));


        UAlt{c} = GSPTB_ComputeSortedHarmonics( ...
            G,Info.Order);
    end


    [Current,Ordered,Diag] = HistoricalComparison( ...
        UReference{s},UAlt,Data,s,KValues,Threshold);


    Historical{Layer} = StoreParticipant( ...
        Historical{Layer},Current,s);


    ReferenceOrdered{Layer} = StoreParticipant( ...
        ReferenceOrdered{Layer},Ordered,s);


    Diagnostics{Layer} = MergeDiagnostics( ...
        Diagnostics{Layer},Diag);


    fprintf('Historical Layer 5: %d/%d, %.2f seconds\n', ...
        s,S,toc(SubjectTimer));
end


ReferenceRuntime(Layer) = toc(CurrentTimer);


CompareScientificOutputs( ...
    Compatible{Layer},Historical{Layer}, ...
    KValues,R,false,false);


TestsPassed = TestsPassed+1;

fprintf('\nTest 6 passed: historical Layer 5 compatibility.\n');



%% 9. Test 7 - Independent Layer 3 aggregation

Layer = 3;

C = 2;


IndependentHistorical = EmptyReference(S,R,NK,C);

IndependentCorrected = EmptyReference(S,R,NK,C);


NumAggregationChecks = 0;

MaxAggregationError = 0;


for s = 1:S

    Appearances = find(~cellfun( ...
        @isempty,Contributions(:,s)));


    NumAppearances = numel(Appearances);


    assert(NumAppearances == ...
        ExpectedAppearanceCount(s));


    if NumAppearances == 0

        continue;
    end


    % Assemble the individual contributions along a new
    % dimension and average independently of the
    % production accumulation implementation.
    Low = nan(NumAppearances,NK,C);

    High = nan(NumAppearances,NK,C);

    Hungarian = nan(NumAppearances,R,C);

    HungarianCorrected = nan(NumAppearances,R,C);

    FC = nan(NumAppearances,2,2,NK,C);


    for a = 1:NumAppearances

        no = Appearances(a);


        Current = Contributions{no,s};

        Ordered = OrderedContributions{no,s};


        Low(a,:,:) = Current.ProjectorLow;

        High(a,:,:) = Current.ProjectorHigh;


        Hungarian(a,:,:) = ...
            Current.HungarianPerHarmonic;


        HungarianCorrected(a,:,:) = ...
            Ordered.HungarianPerHarmonic;


        FC(a,:,:,:,:) = Current.FCSimilarity;
    end


    % Default mean deliberately propagates NaN values.
    IndependentHistorical.ProjectorLow(s,:,:) = ...
        mean(Low,1);


    IndependentHistorical.ProjectorHigh(s,:,:) = ...
        mean(High,1);


    IndependentHistorical.HungarianPerHarmonic(s,:,:) = ...
        mean(Hungarian,1);


    IndependentHistorical.FCSimilarity(s,:,:,:,:) = ...
        mean(FC,1);


    IndependentCorrected.ProjectorLow(s,:,:) = ...
        mean(Low,1);


    IndependentCorrected.ProjectorHigh(s,:,:) = ...
        mean(High,1);


    IndependentCorrected.HungarianPerHarmonic(s,:,:) = ...
        mean(HungarianCorrected,1);


    IndependentCorrected.FCSimilarity(s,:,:,:,:) = ...
        mean(FC,1);


    NumAggregationChecks = NumAggregationChecks+1;
end


Fields = ScientificFields();


for f = 1:numel(Fields)

    Name = Fields{f};


    Error = CompareNumeric( ...
        Compatible{Layer}.(Name), ...
        IndependentHistorical.(Name),Tolerance);


    MaxAggregationError = max( ...
        MaxAggregationError,Error);


    Error = CompareNumeric( ...
        Corrected{Layer}.(Name), ...
        IndependentCorrected.(Name),Tolerance);


    MaxAggregationError = max( ...
        MaxAggregationError,Error);
end


ExpectedCounts = repmat(ExpectedAppearanceCount,1,C);


assert(isequal( ...
    Compatible{Layer}.TestAppearanceCount, ...
    ExpectedCounts));


assert(isequal( ...
    Corrected{Layer}.TestAppearanceCount, ...
    ExpectedCounts));


fprintf('Participant-level aggregation checks: %d\n', ...
    NumAggregationChecks);


fprintf('Maximum independent aggregation error: %.12g\n', ...
    MaxAggregationError);


TestsPassed = TestsPassed+1;

fprintf('\nTest 7 passed: independent Layer 3 aggregation.\n');



%% 10. Test 8 - Corrected Hungarian ordering

NumReferenceAssignments = 0;

NumPreservedOverlaps = 0;

NumReorderedAssignments = 0;


MaxIndividualMeanError = 0;

MaxAggregatedMeanError = 0;

MaxOrderingDifference = 0;


for Layer = 2:5

    % The corrected reference was constructed directly
    % from matchpairs assignments, without using the
    % migrated harmonic comparison function.
    CompareScientificOutputs( ...
        Corrected{Layer},ReferenceOrdered{Layer}, ...
        KValues,R,false,false);


    % No structural projector or FC result may change
    % when switching the Hungarian ordering convention.
    CompareScientificOutputs( ...
        Corrected{Layer},Compatible{Layer}, ...
        KValues,R,false,true);


    HHistorical = ...
        Compatible{Layer}.HungarianPerHarmonic;


    HCorrected = ...
        Corrected{Layer}.HungarianPerHarmonic;


    % Global mean across harmonic indices must be
    % preserved, including after Layer 3 aggregation.
    Error = CompareNumeric( ...
        mean(HHistorical,2), ...
        mean(HCorrected,2),Tolerance);


    MaxAggregatedMeanError = max( ...
        MaxAggregatedMeanError,Error);


    Diag = Diagnostics{Layer};


    NumReferenceAssignments = ...
        NumReferenceAssignments+Diag.NumAssignments;


    NumPreservedOverlaps = ...
        NumPreservedOverlaps+Diag.NumMatchedValues;


    NumReorderedAssignments = ...
        NumReorderedAssignments+Diag.NumReordered;


    MaxIndividualMeanError = max( ...
        MaxIndividualMeanError,Diag.MaxMeanError);


    MaxOrderingDifference = max( ...
        MaxOrderingDifference,Diag.MaxOrderingDifference);


    fprintf(['Layer %d: %d assignments, ' ...
             '%d reordered, %d preserved overlaps\n'], ...
        Layer,Diag.NumAssignments, ...
        Diag.NumReordered,Diag.NumMatchedValues);
end


assert(NumReferenceAssignments == 2160);

assert(NumPreservedOverlaps == 466560);


TestsPassed = TestsPassed+1;

fprintf('\nTest 8 passed: corrected Hungarian ordering.\n');



%% 11. Test 9 - Terminal spectral cutoff consistency

Terminal = find(KValues == R);


assert(isscalar(Terminal));


NumTerminalFCChecks = 0;

NumTerminalProjectorChecks = 0;

NumUndefinedHighProjectors = 0;


MaxTerminalFCError = 0;

MaxTerminalProjectorError = 0;


for Layer = 2:5

    Current = Corrected{Layer};


    if Layer == 3

        Observed = ExpectedAppearanceCount > 0;

    else

        Observed = true(S,1);
    end


    Low = Current.FCSimilarity( ...
        Observed,:,1,Terminal,:);


    High = Current.FCSimilarity( ...
        Observed,:,2,Terminal,:);


    assert(isequaln(Low,High), ...
        'Terminal FC directions differ in Layer %d.', ...
        Layer);


    assert(all(isfinite(Low(:))));


    Error = max(abs(Low(:)-High(:)));


    MaxTerminalFCError = max( ...
        MaxTerminalFCError,Error);


    NumTerminalFCChecks = ...
        NumTerminalFCChecks+numel(Low);


    LowProjector = Current.ProjectorLow( ...
        Observed,Terminal,:);


    Error = max(abs(LowProjector(:)-1));


    assert(Error <= Tolerance);


    MaxTerminalProjectorError = max( ...
        MaxTerminalProjectorError,Error);


    NumTerminalProjectorChecks = ...
        NumTerminalProjectorChecks+numel(LowProjector);


    HighProjector = Current.ProjectorHigh( ...
        :,Terminal,:);


    assert(all(isnan(HighProjector(:))));


    NumUndefinedHighProjectors = ...
        NumUndefinedHighProjectors+numel(HighProjector);
end


% The restored Layer 2 values must be finite and must
% correspond to entries deliberately removed historically.
Restored = Corrected{2}.FCSimilarity( ...
    :, :, 2, Terminal, :);


Removed = Historical{2}.FCSimilarity( ...
    :, :, 2, Terminal, :);


assert(all(isfinite(Restored(:))));

assert(all(isnan(Removed(:))));


NumRestoredTerminalFC = numel(Restored);


% Diagnostic for normalized Laplacian versus diffusion
% with alpha = 0.
DiffusionIndex = find(strcmp( ...
    Corrected{5}.ConditionNames,'Diffusion_0'));


DiffusionLow = Corrected{5}.ProjectorLow( ...
    :,:,DiffusionIndex);


DiffusionHigh = Corrected{5}.ProjectorHigh( ...
    :,KValues < R,DiffusionIndex);


DiffusionFC = Corrected{5}.FCSimilarity( ...
    :,:,:,:,DiffusionIndex);


MaxDiffusionLowDeviation = max( ...
    abs(DiffusionLow(:)-1));


MaxDiffusionHighDeviation = max( ...
    abs(DiffusionHigh(:)-1));


MaxDiffusionFCDeviation = max( ...
    abs(DiffusionFC(:)-1));


fprintf('Restored terminal Layer 2 FC values: %d\n', ...
    NumRestoredTerminalFC);


fprintf('Exact terminal FC direction checks: %d\n', ...
    NumTerminalFCChecks);


fprintf('Diffusion alpha=0 diagnostics:\n');


fprintf('  Maximum low projector deviation: %.12g\n', ...
    MaxDiffusionLowDeviation);


fprintf('  Maximum high projector deviation: %.12g\n', ...
    MaxDiffusionHighDeviation);


fprintf('  Maximum FC similarity deviation: %.12g\n', ...
    MaxDiffusionFCDeviation);


TestsPassed = TestsPassed+1;

fprintf('\nTest 9 passed: terminal cutoff consistency.\n');



%% 12. Test 10 - Output metadata and archive integrity


%% 12.1. Independently specified condition names

ExpectedNames = cell(1,5);


ExpectedNames{2} = { ...
    'FiberCount','MedianLength','MedianFA','MedianADC'};


ExpectedNames{3} = { ...
    'AllEdges_AllValues','ConsensusEdges_AllValues'};


ExpectedNames{4} = cell(1,24);


c = 1;


for ker = 1:numel(KernelNames)

    for d = 1:numel(DensityLevels)

        for st = 1:numel(SparsificationTypes)

            ExpectedNames{4}{c} = sprintf( ...
                '%s_%s_%g',KernelNames{ker}, ...
                SparsificationTypes{st}, ...
                DensityLevels(d));


            c = c+1;
        end
    end
end


ExpectedNames{5} = { ...
    'Laplacian','Adjacency','Modularity', ...
    'Diffusion_0','Diffusion_05','Diffusion_1'};



%% 12.2. Verify both ordering configurations

NumMetadataChecks = 0;


for Order = [false,true]

    if Order

        Archives = CorrectedArchives;

        Directory = CorrectedDirectory;

    else

        Archives = CompatibleArchives;

        Directory = HistoricalDirectory;
    end


    for Layer = 2:5

        Loaded = Archives{Layer};


        Out = Loaded.Out;

        Metadata = Loaded.Metadata;


        C = numel(ExpectedNames{Layer});


        assert(isequal(Out.ConditionNames, ...
            ExpectedNames{Layer}));


        assert(isequal(Out.KValues,KValues));

        assert(isequal(Out.KValuesLow,KValues));

        assert(isequal(Out.KValuesHigh,R-KValues));


        assert(isequal(Out.SubjectIndices(:), ...
            Data.SubjectIndices(:)));


        assert(isequal(Out.RegionIndices(:), ...
            Geometry.RegionIndices(:)));


        assert(Out.Layer == Layer);


        assert(isequal( ...
            Out.HungarianReferenceOrder,Order));


        assert(isequal(size(Out.ProjectorLow), ...
            [S,NK,C]));


        assert(isequal(size(Out.ProjectorHigh), ...
            [S,NK,C]));


        assert(isequal(size(Out.HungarianPerHarmonic), ...
            [S,R,C]));


        assert(isequal(size(Out.FCSimilarity), ...
            [S,2,2,NK,C]));


        assert(Metadata.Layer == Layer);


        assert(Metadata.ReferenceProperty == 3);


        assert(Metadata.NumSubjects == S);

        assert(Metadata.NumRegions == R);


        assert(Metadata.RetainTerminalHighFC);


        assert(strcmp(Metadata.FCMask,'offdiag'));


        assert(isequal( ...
            Metadata.HungarianReferenceOrder,Order));


        assert(all(Out.Completed));


        assert(all(isfinite(Out.Runtime)));

        assert(all(Out.Runtime >= 0));


        assert(~isfile(CheckpointFile(Directory,Layer)));


        if Layer == 3

            assert(isequaln(Metadata.Splits,Splits));


            assert(isequal( ...
                Out.TestAppearanceCount, ...
                repmat(ExpectedAppearanceCount,1,C)));


            assert(isequal( ...
                Out.PopulationMethods,[1,3]));


            assert(Out.NumDistanceBins == 20);

        else

            assert(isempty(Metadata.Splits));
        end


        NumMetadataChecks = NumMetadataChecks+1;
    end
end


assert(isequal(Corrected{2}.PropertyIndices, ...
    [1,5,6,7]));


assert(isequal(Corrected{4}.KernelNames, ...
    KernelNames));


assert(isequal(Corrected{4}.DensityLevels, ...
    DensityLevels));


assert(isequal(Corrected{4}.SparsificationTypes, ...
    SparsificationTypes));


assert(isequal(Corrected{5}.GSONames,GSONames));


assert(isequal(Corrected{5}.AlphaLevels,AlphaLevels));


TestsPassed = TestsPassed+1;

fprintf('\nTest 10 passed: metadata and archive integrity.\n');



%% 13. Test 11 - Checkpoint recovery and resumption


%% 13.1. Construct partial participant-wise checkpoints

for Layer = [2,4,5]

    Loaded = CorrectedArchives{Layer};


    Out = Loaded.Out;

    Metadata = Loaded.Metadata;

    ArchivedCfg = Loaded.Cfg;


    State = struct();


    State.Completed = false(S,1);

    State.Completed(1:NumCompletedSubjects) = true;


    State.Runtime = zeros(S,1);

    State.NumNonfiniteFC = zeros(S,1);


    Pending = ~State.Completed;


    % Construct the completed prefix using the independent
    % reference computations.
    Ref = ReferenceOrdered{Layer};


    Out.ProjectorLow = Ref.ProjectorLow;

    Out.ProjectorHigh = Ref.ProjectorHigh;

    Out.HungarianPerHarmonic = Ref.HungarianPerHarmonic;

    Out.FCSimilarity = Ref.FCSimilarity;


    Out.ProjectorLow(Pending,:,:) = NaN;

    Out.ProjectorHigh(Pending,:,:) = NaN;

    Out.HungarianPerHarmonic(Pending,:,:) = NaN;

    Out.FCSimilarity(Pending,:,:,:,:) = NaN;


    Out = rmfield(Out, ...
        {'Completed','Runtime','NumNonfiniteFC'});


    for s = 1:NumCompletedSubjects

        State.NumNonfiniteFC(s) = nnz( ...
            ~isfinite(Out.FCSimilarity(s,:,:,:,:)));
    end


    WriteCheckpoint( ...
        CheckpointFile(RecoveryDirectory,Layer), ...
        Out,State,ArchivedCfg,Metadata);
end



%% 13.2. Construct a partial Layer 3 checkpoint

Layer = 3;


Loaded = CorrectedArchives{Layer};


Out = Loaded.Out;

Metadata = Loaded.Metadata;

ArchivedCfg = Loaded.Cfg;


State = RecoveryState{Layer};


State.Completed = false(NumOuter,1);

State.Completed(1:NumCompletedSplits) = true;


State.Runtime = zeros(NumOuter,1);

State.NumNonfiniteFC = zeros(NumOuter,1);


for no = 1:NumCompletedSplits

    Test = Splits.leftout{no};


    for ii = 1:numel(Test)

        s = Test(ii);


        Current = OrderedContributions{no,s};


        State.NumNonfiniteFC(no) = ...
            State.NumNonfiniteFC(no)+ ...
            nnz(~isfinite(Current.FCSimilarity));
    end
end


% The production Layer 3 checkpoint stores the sums
% and counts in State, not finalized averages in Out.
Out.ProjectorLow(:) = NaN;

Out.ProjectorHigh(:) = NaN;

Out.HungarianPerHarmonic(:) = NaN;

Out.FCSimilarity(:) = NaN;


Out = rmfield(Out, ...
    {'Completed','Runtime','NumNonfiniteFC', ...
     'TestAppearanceCount'});


WriteCheckpoint( ...
    CheckpointFile(RecoveryDirectory,Layer), ...
    Out,State,ArchivedCfg,Metadata);



%% 13.3. Resume all four incomplete analyses

ExecutionOpts = BaseExecutionOpts;


ExecutionOpts.DataDirSave = RecoveryDirectory;

ExecutionOpts.HungarianReferenceOrder = true;

ExecutionOpts.Resume = true;

ExecutionOpts.CheckpointEvery = 1;


CurrentTimer = tic;


RunAnalysis(ExecutionOpts);


RecoveryRuntime = toc(CurrentTimer);


NumRecoveredArchives = 0;


for Layer = 2:5

    Loaded = load(ResultFile(RecoveryDirectory,Layer));


    Recovered = Loaded.Out;


    CompareScientificOutputs( ...
        Recovered,Corrected{Layer}, ...
        KValues,R,false,false);


    assert(all(Recovered.Completed));


    assert(isequaln(Loaded.Metadata, ...
        CorrectedArchives{Layer}.Metadata));


    assert(isequaln(Loaded.Cfg, ...
        CorrectedArchives{Layer}.Cfg));


    assert(isequal(Recovered.NumNonfiniteFC, ...
        Corrected{Layer}.NumNonfiniteFC));


    if Layer == 3

        assert(isequal( ...
            Recovered.TestAppearanceCount, ...
            Corrected{Layer}.TestAppearanceCount));
    end


    assert(~isfile( ...
        CheckpointFile(RecoveryDirectory,Layer)));


    NumRecoveredArchives = NumRecoveredArchives+1;
end



%% 13.4. Resume completed archives

BeforeResume = cell(1,5);


for Layer = 2:5

    BeforeResume{Layer} = load( ...
        ResultFile(RecoveryDirectory,Layer));
end


CurrentTimer = tic;


RunAnalysis(ExecutionOpts);


CompletedResumeRuntime = toc(CurrentTimer);


NumUnchangedArchives = 0;


for Layer = 2:5

    AfterResume = load( ...
        ResultFile(RecoveryDirectory,Layer));


    assert(isequaln( ...
        BeforeResume{Layer},AfterResume), ...
        'Completed archive changed during resumption.');


    NumUnchangedArchives = NumUnchangedArchives+1;
end


TestsPassed = TestsPassed+1;

fprintf('\nTest 11 passed: checkpoint recovery and resumption.\n');



%% 14. Test 12 - Incompatible archive rejection

InvalidOpts = BaseExecutionOpts;


InvalidOpts.DataDirSave = InvalidDirectory;

InvalidOpts.HungarianReferenceOrder = true;

InvalidOpts.Resume = true;

InvalidOpts.Layers = 2;


NumRejected = 0;



%% 14.1. Incompatible completed archive metadata

InvalidCases = { ...
    'Ordering', ...
    'Subjects', ...
    'Regions', ...
    'Cutoffs', ...
    'Conditions', ...
    'Configuration'};


for i = 1:numel(InvalidCases)

    Loaded = CorrectedArchives{2};

    Out = Loaded.Out;

    Metadata = Loaded.Metadata;

    ArchivedCfg = Loaded.Cfg;

    switch InvalidCases{i}

        case 'Ordering'

            Metadata.HungarianReferenceOrder = false;

        case 'Subjects'

            Metadata.SubjectIndices = ...
                flipud(Metadata.SubjectIndices);

        case 'Regions'

            Metadata.RegionIndices = ...
                flipud(Metadata.RegionIndices);

        case 'Cutoffs'

            Metadata.KValues(1) = 6;

        case 'Conditions'

            Metadata.Specification.ConditionNames{1} = ...
                'InvalidCondition';

        case 'Configuration'

            ArchivedCfg.Data.ScrubbingThreshold = 0.6;
    end

    File = ResultFile(InvalidDirectory,2);

    WriteResult(File,Out,ArchivedCfg,Metadata);

    if strcmp(InvalidCases{i},'Configuration')
    
        ExpectedError = ...
            'Incompatible archived configuration';
    
    else
    
        ExpectedError = ...
            'Incompatible archived analysis metadata';
    end
    
    AssertRejected( ...
        @() RunAnalysis(InvalidOpts), ...
        ExpectedError);
   
    delete(File);

    NumRejected = NumRejected+1;
end



%% 14.2. Invalid completed result dimensions

Loaded = CorrectedArchives{2};


Out = Loaded.Out;

Metadata = Loaded.Metadata;

ArchivedCfg = Loaded.Cfg;


Out.ProjectorLow = Out.ProjectorLow(:,:,1:3);


File = ResultFile(InvalidDirectory,2);


WriteResult(File,Out,ArchivedCfg,Metadata);


AssertRejected( ...
    @() RunAnalysis(InvalidOpts), ...
    'Invalid archived ProjectorLow dimensions.');


delete(File);


NumRejected = NumRejected+1;



%% 14.3. Noncontiguous participant completion state

Loaded = CorrectedArchives{2};


Out = Loaded.Out;

Metadata = Loaded.Metadata;

ArchivedCfg = Loaded.Cfg;


State = struct();


State.Completed = false(S,1);

State.Completed([1,3]) = true;


State.Runtime = zeros(S,1);

State.NumNonfiniteFC = zeros(S,1);


Out.ProjectorLow(~State.Completed,:,:) = NaN;

Out.ProjectorHigh(~State.Completed,:,:) = NaN;

Out.HungarianPerHarmonic(~State.Completed,:,:) = NaN;

Out.FCSimilarity(~State.Completed,:,:,:,:) = NaN;


Out = rmfield(Out, ...
    {'Completed','Runtime','NumNonfiniteFC'});


File = CheckpointFile(InvalidDirectory,2);


WriteCheckpoint(File,Out,State,ArchivedCfg,Metadata);


AssertRejected( ...
    @() RunAnalysis(InvalidOpts), ...
    'Noncontiguous checkpoint completion state');


delete(File);


NumRejected = NumRejected+1;



%% 14.4. Invalid population accumulation counts

Loaded = CorrectedArchives{3};


Out = Loaded.Out;

Metadata = Loaded.Metadata;

ArchivedCfg = Loaded.Cfg;


State = RecoveryState{3};


State.Completed = false(NumOuter,1);

State.Completed(1:NumCompletedSplits) = true;


State.Runtime = zeros(NumOuter,1);

State.NumNonfiniteFC = zeros(NumOuter,1);


% Introduce an inconsistent test appearance count.
State.HungarianCount(1,1) = ...
    State.HungarianCount(1,1)+1;


Out.ProjectorLow(:) = NaN;

Out.ProjectorHigh(:) = NaN;

Out.HungarianPerHarmonic(:) = NaN;

Out.FCSimilarity(:) = NaN;


Out = rmfield(Out, ...
    {'Completed','Runtime','NumNonfiniteFC', ...
     'TestAppearanceCount'});


File = CheckpointFile(InvalidDirectory,3);


WriteCheckpoint(File,Out,State,ArchivedCfg,Metadata);


InvalidOpts.Layers = 3;


AssertRejected( ...
    @() RunAnalysis(InvalidOpts), ...
    'Inconsistent Hungarian appearance counts');


delete(File);


NumRejected = NumRejected+1;


assert(NumRejected == 9);


TestsPassed = TestsPassed+1;

fprintf('\nTest 12 passed: incompatible archive rejection.\n');



%% 15. Final validation summary


%% 15.1. Computational scope

NumHistoricalAssignments = 0;

NumFilteredFC = 0;

NumFCComparisons = 0;

NumLowProjectors = 0;

NumFiniteHighProjectors = 0;

NumUndefinedHighProjectorsReference = 0;


for Layer = 2:5

    Diag = Diagnostics{Layer};


    NumHistoricalAssignments = ...
        NumHistoricalAssignments+ ...
        Diag.NumHistoricalAssignments;


    NumFilteredFC = ...
        NumFilteredFC+Diag.NumFilteredFC;


    NumFCComparisons = ...
        NumFCComparisons+Diag.NumFCComparisons;


    NumLowProjectors = ...
        NumLowProjectors+Diag.NumLowProjectors;


    NumFiniteHighProjectors = ...
        NumFiniteHighProjectors+ ...
        Diag.NumFiniteHighProjectors;


    NumUndefinedHighProjectorsReference = ...
        NumUndefinedHighProjectorsReference+ ...
        Diag.NumUndefinedHighProjectors;
end


assert(NumHistoricalAssignments == 10800);

assert(NumFCComparisons == 43200);

assert(NumFilteredFC == 48000);



%% 15.2. Print the validation results

fprintf('\n===================================================\n');

fprintf('Structure-function integration validation summary\n');

fprintf('===================================================\n\n');


fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);


fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Outer splits: %d\n',NumOuter);


fprintf('Historical Hungarian assignments: %d\n', ...
    NumHistoricalAssignments);


fprintf('Migrated Hungarian assignments per execution: %d\n', ...
    NumReferenceAssignments);


fprintf('Filtered FC matrices in reference computation: %d\n', ...
    NumFilteredFC);


fprintf('FC similarity contributions compared: %d\n', ...
    NumFCComparisons);


fprintf('Low projector contributions: %d\n', ...
    NumLowProjectors);


fprintf('Finite high projector contributions: %d\n', ...
    NumFiniteHighProjectors);


fprintf('Undefined high projector contributions: %d\n', ...
    NumUndefinedHighProjectorsReference);


fprintf('Reference ordering checks: %d\n', ...
    NumReferenceAssignments);


fprintf('Non-reference-ordered assignments: %d\n', ...
    NumReorderedAssignments);


fprintf('Preserved individual matched overlaps: %d\n', ...
    NumPreservedOverlaps);


fprintf('Maximum individual Hungarian mean error: %.12g\n', ...
    MaxIndividualMeanError);


fprintf('Maximum aggregated Hungarian mean error: %.12g\n', ...
    MaxAggregatedMeanError);


fprintf('Maximum Hungarian ordering difference: %.12g\n', ...
    MaxOrderingDifference);


fprintf('Independent Layer 3 aggregation checks: %d\n', ...
    NumAggregationChecks);


fprintf('Maximum independent aggregation error: %.12g\n', ...
    MaxAggregationError);


fprintf('Restored terminal Layer 2 FC values: %d\n', ...
    NumRestoredTerminalFC);


fprintf('Exact terminal FC direction checks: %d\n', ...
    NumTerminalFCChecks);


fprintf('Terminal low projector checks: %d\n', ...
    NumTerminalProjectorChecks);


fprintf('Undefined terminal high projector checks: %d\n', ...
    NumUndefinedHighProjectors);


fprintf('Maximum terminal FC direction error: %.12g\n', ...
    MaxTerminalFCError);


fprintf('Maximum terminal low projector error: %.12g\n', ...
    MaxTerminalProjectorError);


fprintf('Archive metadata checks: %d\n', ...
    NumMetadataChecks);


fprintf('Recovered archives: %d/4\n', ...
    NumRecoveredArchives);


fprintf('Unchanged completed archives: %d/4\n', ...
    NumUnchangedArchives);


fprintf('Incompatible archives rejected: %d/9\n', ...
    NumRejected);



%% 15.3. Runtime summary

fprintf('\nRuntime summary\n');

fprintf('---------------\n');


for Layer = 2:5

    fprintf('Historical Layer %d reference: %.2f seconds\n', ...
        Layer,ReferenceRuntime(Layer));
end


fprintf('Total historical reference computation: %.2f seconds\n', ...
    sum(ReferenceRuntime));


fprintf('Historical-compatible execution: %.2f seconds\n', ...
    HistoricalCompatibleRuntime);


fprintf('Corrected execution: %.2f seconds\n', ...
    CorrectedRuntime);


fprintf('Checkpoint recovery: %.2f seconds\n', ...
    RecoveryRuntime);


fprintf('Completed archive resumption: %.2f seconds\n', ...
    CompletedResumeRuntime);


fprintf('Total validation time: %.2f seconds\n', ...
    toc(TotalTimer));



%% 15.4. Cleanup

assert(TestsPassed == NumTests, ...
    'Not all validation tests passed.');


rmdir(ValidationRoot,'s');


assert(~isfolder(ValidationRoot));


fprintf('\nTemporary validation archives removed.\n');


fprintf('\nStructure-function integration validation PASSED.\n');



%% Local functions


function RunAnalysis(ExecutionOpts)
% Execute the production script in an isolated function
% workspace, preventing its script-level variables from
% overwriting the validation workspace.

    Script_CompareSF;
end



function Splits = CreateReducedOuterSplits( ...
    FamilyKernel,NumOuter)
% Construct reduced-cohort family-aware outer partitions
% with exactly 20 percent held-out participants.

    S = size(FamilyKernel,1);


    assert(isequal(size(FamilyKernel),[S,S]));

    assert(isequal(FamilyKernel,FamilyKernel'));

    assert(all(diag(FamilyKernel) == 1));


    FamilyGraph = graph( ...
        logical(FamilyKernel-eye(S)));


    FamilyID = conncomp(FamilyGraph);


    Families = unique(FamilyID);


    NumFamilies = numel(Families);


    Members = cell(1,NumFamilies);


    for f = 1:NumFamilies

        Members{f} = find(FamilyID == Families(f));
    end


    fprintf('Reduced-cohort family components: %d\n', ...
        NumFamilies);


    TargetTestSize = round(0.2*S);


    Splits = struct();

    Splits.tt = cell(1,NumOuter);

    Splits.leftout = cell(1,NumOuter);


    for no = 1:NumOuter

        Success = false;


        for Attempt = 1:10000

            Order = randperm(NumFamilies);


            Test = [];


            for f = Order

                Current = Members{f};


                if numel(Test)+numel(Current) ...
                        <= TargetTestSize

                    Test = [Test,Current]; %#ok<AGROW>
                end


                if numel(Test) == TargetTestSize

                    Success = true;

                    break;
                end
            end


            if Success

                break;
            end
        end


        assert(Success, ...
            'Could not construct a reduced outer split.');


        Test = sort(Test(:));


        Train = setdiff((1:S)',Test);


        Splits.tt{no} = Train;

        Splits.leftout{no} = Test;
    end
end



function Out = EmptyReference(S,R,NK,C)
% Allocate the scientific result fields.

    Out = struct();


    Out.ProjectorLow = nan(S,NK,C);

    Out.ProjectorHigh = nan(S,NK,C);


    Out.HungarianPerHarmonic = nan(S,R,C);


    Out.FCSimilarity = nan(S,2,2,NK,C);
end



function Diag = EmptyDiagnostics()
% Initialize reference computation diagnostics.

    Diag = struct();


    Diag.NumAssignments = 0;

    Diag.NumHistoricalAssignments = 0;

    Diag.NumMatchedValues = 0;

    Diag.NumReordered = 0;


    Diag.NumFilteredFC = 0;

    Diag.NumFCComparisons = 0;


    Diag.NumLowProjectors = 0;

    Diag.NumFiniteHighProjectors = 0;

    Diag.NumUndefinedHighProjectors = 0;


    Diag.MaxMeanError = 0;

    Diag.MaxOrderingDifference = 0;
end



function Diag = MergeDiagnostics(A,B)
% Combine count and maximum-error diagnostics.

    Diag = A;


    Fields = fieldnames(A);


    for f = 1:numel(Fields)

        Name = Fields{f};


        if startsWith(Name,'Max')

            Diag.(Name) = max(A.(Name),B.(Name));

        else

            Diag.(Name) = A.(Name)+B.(Name);
        end
    end
end



function [Historical,Ordered,Diag] = HistoricalComparison( ...
    UBase,UAlt,Data,s,KValues,Threshold)
% Reproduce the historical spectral-cutoff-wise combined
% comparison and independently reconstruct corrected
% reference-based Hungarian ordering.



    %% 1. Initialize the participant-level results

    R = size(UBase,1);

    C = numel(UAlt);

    NK = numel(KValues);


    Historical = EmptyReference(1,R,NK,C);


    Diag = EmptyDiagnostics();



    %% 2. Historical combined comparison at each cutoff

    for k = 1:NK

        K = KValues(k);


        FCBase = nan(R,R,1,2,2,1,1);

        FCAlt = nan(R,R,1,2,2,1,C);


        for session = 1:2

            if session == 1

                X = Data.X_REST1{s};

            else

                X = Data.X_REST2{s};
            end


            FD = Data.FramewiseDisplacement( ...
                :,s,(session-1)*2+(1:2));


            [FL,FH] = GSPTB_ComputeFilteredFC( ...
                UBase,X,FD,K,Threshold);


            FCBase(:,:,1,session,1,1,1) = FL;

            FCBase(:,:,1,session,2,1,1) = FH;


            for c = 1:C

                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    UAlt{c},X,FD,K,Threshold);


                FCAlt(:,:,1,session,1,1,c) = FL;

                FCAlt(:,:,1,session,2,1,c) = FH;
            end
        end


        Current = ...
            GSPTB_CompareStructureFunction_Original( ...
            {UBase},UAlt,K,FCBase,FCAlt);


        Historical.ProjectorLow(:,k,:) = ...
            reshape(Current.ProjectorLow,1,1,C);


        Historical.ProjectorHigh(:,k,:) = ...
            reshape(Current.ProjectorHigh,1,1,C);


        Historical.FCSimilarity(:,:,:,k,:) = ...
            reshape(Current.FCSimilarity,1,2,2,1,C);


        if k == 1

            Historical.HungarianPerHarmonic = ...
                reshape(permute( ...
                reshape(Current.Hungarian,C,R), ...
                [2,1]),1,R,C);
        end


        Diag.NumHistoricalAssignments = ...
            Diag.NumHistoricalAssignments+C;


        Diag.NumFilteredFC = ...
            Diag.NumFilteredFC+4*(C+1);


        Diag.NumFCComparisons = ...
            Diag.NumFCComparisons+4*C;


        Diag.NumLowProjectors = ...
            Diag.NumLowProjectors+C;


        Diag.NumFiniteHighProjectors = ...
            Diag.NumFiniteHighProjectors+ ...
            nnz(isfinite(Current.ProjectorHigh));


        Diag.NumUndefinedHighProjectors = ...
            Diag.NumUndefinedHighProjectors+ ...
            nnz(isnan(Current.ProjectorHigh));
    end



    %% 3. Independently reconstruct corrected ordering

    Ordered = Historical;


    for c = 1:C

        W = abs(double(UBase)'*double(UAlt{c})).^2;


        Pairs = matchpairs(1-W,1e6);


        assert(size(Pairs,1) == R);


        assert(isequal(sort(Pairs(:,1)),(1:R)'));

        assert(isequal(sort(Pairs(:,2)),(1:R)'));


        HistoricalValues = reshape( ...
            Historical.HungarianPerHarmonic(1,:,c), ...
            [],1);


        ExpectedHistorical = nan(R,1);

        CorrectedValues = nan(R,1);


        % Explicit assignment, independently of the
        % migrated reference-order implementation.
        for p = 1:R

            ReferenceIndex = Pairs(p,1);

            AlternativeIndex = Pairs(p,2);


            Value = W(ReferenceIndex,AlternativeIndex);


            ExpectedHistorical(p) = Value;

            CorrectedValues(ReferenceIndex) = Value;
        end


        assert(isequaln( ...
            HistoricalValues,ExpectedHistorical));


        assert(isequaln(sort(HistoricalValues), ...
            sort(CorrectedValues)));


        MeanError = abs( ...
            mean(HistoricalValues)-mean(CorrectedValues));


        assert(MeanError <= 1e-12);


        Ordered.HungarianPerHarmonic(1,:,c) = ...
            CorrectedValues';


        Diag.NumAssignments = Diag.NumAssignments+1;


        Diag.NumMatchedValues = ...
            Diag.NumMatchedValues+R;


        if ~isequal(Pairs(:,1),(1:R)')

            Diag.NumReordered = Diag.NumReordered+1;
        end


        Diag.MaxMeanError = max( ...
            Diag.MaxMeanError,MeanError);


        Diag.MaxOrderingDifference = max( ...
            Diag.MaxOrderingDifference, ...
            max(abs(HistoricalValues-CorrectedValues)));
    end
end



function Out = StoreParticipant(Out,Current,s)
% Store the scientific results of one participant.

    Out.ProjectorLow(s,:,:) = Current.ProjectorLow;


    Out.ProjectorHigh(s,:,:) = Current.ProjectorHigh;


    Out.HungarianPerHarmonic(s,:,:) = ...
        Current.HungarianPerHarmonic;


    Out.FCSimilarity(s,:,:,:,:) = Current.FCSimilarity;
end



function State = EmptyPopulationState(S,R,NK,C)
% Initialize the historical population accumulators.

    State = struct();


    State.StructuralSum_Low = zeros(S,NK,C);

    State.StructuralSum_High = zeros(S,NK,C);


    State.HungarianSum = zeros(S,R,C);


    State.FunctionalSum = zeros(S,2,2,NK,C);


    State.StructuralCount = zeros(S,NK,C);

    State.HungarianCount = zeros(S,C);


    State.FunctionalCount = zeros(S,2,2,NK,C);
end



function State = AccumulateHistorical( ...
    State,Current,s,KValues,R)
% Reproduce the historical cutoff-wise accumulation
% procedure, including unconditional FC count increments.

    NK = numel(KValues);


    for k = 1:NK

        State.StructuralSum_Low(s,k,:) = ...
            State.StructuralSum_Low(s,k,:) + ...
            Current.ProjectorLow(:,k,:);


        State.StructuralCount(s,k,:) = ...
            State.StructuralCount(s,k,:) + 1;


        if KValues(k) < R

            State.StructuralSum_High(s,k,:) = ...
                State.StructuralSum_High(s,k,:) + ...
                Current.ProjectorHigh(:,k,:);
        end


        State.FunctionalSum(s,:,:,k,:) = ...
            State.FunctionalSum(s,:,:,k,:) + ...
            Current.FCSimilarity(:,:,:,k,:);


        State.FunctionalCount(s,:,:,k,:) = ...
            State.FunctionalCount(s,:,:,k,:) + 1;


        if k == 1

            State.HungarianSum(s,:,:) = ...
                State.HungarianSum(s,:,:) + ...
                Current.HungarianPerHarmonic;


            State.HungarianCount(s,:) = ...
                State.HungarianCount(s,:) + 1;
        end
    end
end



function Out = FinalizePopulationReference(State,KValues,R)
% Reproduce the historical final participant averages.

    S = size(State.HungarianCount,1);

    C = size(State.HungarianCount,2);


    Out = struct();


    Out.ProjectorLow = ...
        State.StructuralSum_Low ./ ...
        State.StructuralCount;


    Out.ProjectorHigh = ...
        State.StructuralSum_High ./ ...
        State.StructuralCount;


    Out.ProjectorHigh(:,KValues == R,:) = NaN;


    Out.HungarianPerHarmonic = ...
        State.HungarianSum ./ ...
        reshape(State.HungarianCount,S,1,C);


    Out.FCSimilarity = ...
        State.FunctionalSum ./ ...
        State.FunctionalCount;


    Out.TestAppearanceCount = State.HungarianCount;
end



function Fields = ScientificFields()
% Scientific outputs shared by all four analyses.

    Fields = { ...
        'ProjectorLow', ...
        'ProjectorHigh', ...
        'HungarianPerHarmonic', ...
        'FCSimilarity'};
end



function CompareScientificOutputs( ...
    A,B,KValues,R,ExcludeTerminalHighFC,ExcludeHungarian)
% Require exact numerical agreement of the scientific
% outputs, with explicitly specified exclusions for the
% two intentional numerical corrections.

    Fields = ScientificFields();


    for f = 1:numel(Fields)

        Name = Fields{f};


        if ExcludeHungarian && ...
                strcmp(Name,'HungarianPerHarmonic')

            continue;
        end


        X = A.(Name);

        Y = B.(Name);


        if ExcludeTerminalHighFC && ...
                strcmp(Name,'FCSimilarity')

            X(:,:,2,KValues == R,:) = NaN;

            Y(:,:,2,KValues == R,:) = NaN;
        end


        assert(isequaln(X,Y), ...
            'Exact scientific mismatch in field %s.',Name);
    end
end



function Error = CompareNumeric(A,B,Tolerance)
% Compare numerical arrays within a specified tolerance,
% requiring identical dimensions and NaN patterns.

    assert(isequal(size(A),size(B)));


    assert(isequal(isnan(A),isnan(B)));


    assert(~any(isinf(A(:))));

    assert(~any(isinf(B(:))));


    Valid = isfinite(A) & isfinite(B);


    if any(Valid(:))

        Error = max(abs( ...
            double(A(Valid))-double(B(Valid))));

    else

        Error = 0;
    end


    assert(Error <= Tolerance, ...
        'Numerical tolerance exceeded: %.12g.',Error);
end



function File = ResultFile(Directory,Layer)
% Return the final result archive path.

    File = fullfile(Directory,sprintf( ...
        'Paper3_Layer%d_StructureFunction.mat',Layer));
end



function File = CheckpointFile(Directory,Layer)
% Return the intermediate checkpoint archive path.

    File = fullfile(Directory,sprintf( ...
        'Paper3_Layer%d_StructureFunction_Checkpoint.mat', ...
        Layer));
end



function WriteCheckpoint(File,Out,State,Cfg,Metadata)
% Write a controlled checkpoint for recovery validation.

    save(File,'Out','State','Cfg','Metadata','-v7.3');
end



function WriteResult(File,Out,Cfg,Metadata)
% Write a controlled result archive for rejection tests.

    save(File,'Out','Cfg','Metadata','-v7.3');
end



function AssertRejected(Call,ExpectedMessage)
% Verify rejection of an incompatible archive.
%
% When an expected error message is supplied, require
% the error to originate from the intended safeguard.

    Rejected = false;


    try

        Call();

    catch ME

        Rejected = true;


        if ~isempty(ExpectedMessage)

            assert(contains(ME.message,ExpectedMessage), ...
                'Unexpected rejection reason: %s', ...
                ME.message);
        end


        fprintf('Rejected as expected: %s\n',ME.message);
    end


    assert(Rejected, ...
        'An incompatible archive was not rejected.');
end