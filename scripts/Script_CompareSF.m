%% Script_CompareSF
%
% Description
% -----------
%   Paper 3 - Structure-function comparisons for Layers 2-5.
%
%   Layer 2:
%       Structural connectivity properties.
%
%   Layer 3:
%       Individualized versus population harmonic bases.
%
%   Layer 4:
%       Affinity graph construction.
%
%   Layer 5:
%       Graph shift operators.
%
%   Structural comparisons quantify optimally matched
%   squared harmonic overlaps and normalized projector
%   similarities.
%
%   Functional comparisons quantify Pearson similarities
%   between filtered functional connectivity matrices.
%
%   Layers 2, 4 and 5 use a shared participant-wise
%   execution framework.
%
%   Layer 3 uses a separate outer-split-wise framework,
%   constructing population connectomes exclusively from
%   training participants and comparing harmonic bases
%   exclusively in held-out participants.
%
% Notes
% -----
%   - Lausanne 2018 Scale 3, cortex only.
%   - Normalized fiber density is the reference property.
%   - Structural adjacency matrices are converted to double
%     precision, following the historical implementation.
%   - Historical layer-specific graph operator conventions
%     are preserved.
%   - Structural comparisons are computed once per basis
%     pair across all spectral cutoffs.
%   - Filtered FC matrices are processed one participant
%     and one spectral cutoff at a time.
%   - Hungarian similarities are organized according to
%     reference harmonic indices by default.
%   - Historical Hungarian ordering remains available
%     for numerical compatibility testing.
%   - Complementary high-frequency projector similarities
%     are undefined at the terminal spectral cutoff.
%   - Terminal high-pass FC similarities are retained.
%   - Layer 3 preserves the historical accumulation order
%     and missing-value propagation.
%   - Compatible incomplete analyses can be resumed.
%   - Plotting is performed separately.
%
% Outputs
% -------
%   Paper3_Layer2_StructureFunction.mat
%   Paper3_Layer3_StructureFunction.mat
%   Paper3_Layer4_StructureFunction.mat
%   Paper3_Layer5_StructureFunction.mat
%
%   Each final archive contains Out, Cfg and Metadata.
%
%   Intermediate checkpoint archives additionally contain
%   the completion state and, for Layer 3, accumulated
%   sums and counts.
%
% Dependencies
% ------------
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_LoadPredictionSplits
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputePopulationConnectome
%   GSPTB_GetPopulationConnectomeHarmonics
%   GSPTB_ComputeAffinityMatrix
%   GSPTB_SparsifyAffinityMatrix
%   GSPTB_ComputeFilteredFC
%   GSPTB_CompareHarmonicBases
%   GSPTB_ComputeFCSimilarity



%% 1. User-defined execution settings

if ~exist('ExecutionOpts','var')

    clear;
    clc;

    ExecutionOpts = struct();
end

if ~isfield(ExecutionOpts,'Root')

    ExecutionOpts.Root = '/path/to/Inputs';
end

if ~isfield(ExecutionOpts,'DataDirSave')

    ExecutionOpts.DataDirSave = '/path/to/Results';
end

if ~isfield(ExecutionOpts,'ValidationMode')

    ExecutionOpts.ValidationMode = false;
end

if ~isfield(ExecutionOpts,'Resume')

    ExecutionOpts.Resume = ~ExecutionOpts.ValidationMode;
end

if ~isfield(ExecutionOpts,'Layers')

    ExecutionOpts.Layers = 2:5;
end

if ~isfield(ExecutionOpts,'HungarianReferenceOrder')

    ExecutionOpts.HungarianReferenceOrder = true;
end

if ~isfield(ExecutionOpts,'CheckpointEvery')

    ExecutionOpts.CheckpointEvery = 1;
end

% Validate execution settings.
assert(islogical(ExecutionOpts.ValidationMode) && ...
    isscalar(ExecutionOpts.ValidationMode));

assert(islogical(ExecutionOpts.Resume) && ...
    isscalar(ExecutionOpts.Resume));

assert(islogical(ExecutionOpts.HungarianReferenceOrder) && ...
    isscalar(ExecutionOpts.HungarianReferenceOrder));

validateattributes(ExecutionOpts.Layers,{'numeric'}, ...
    {'vector','real','finite','integer','nonempty'});

assert(all(ismember(ExecutionOpts.Layers,2:5)));

assert(numel(unique(ExecutionOpts.Layers)) == ...
    numel(ExecutionOpts.Layers));

validateattributes(ExecutionOpts.CheckpointEvery, ...
    {'numeric'}, ...
    {'scalar','real','finite','integer','positive'});

Root = ExecutionOpts.Root;

DataDirSave = ExecutionOpts.DataDirSave;

if ~isfolder(DataDirSave)

    mkdir(DataDirSave);
end

ExecutionTimer = tic;



%% 2. Analysis configuration and data loading


%% 2.1. Shared configuration

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

if ExecutionOpts.ValidationMode

    Cfg.Data.ToLoad = ExecutionOpts.ToLoad;

    Cfg.Prediction.NumOuterSplits = ...
        ExecutionOpts.NumOuterSplits;

    Cfg.Prediction.NumInnerFolds = ...
        ExecutionOpts.NumInnerFolds;
end


%% 2.2. Geometry

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

R = Cfg.Atlas.NumRegions;

assert(R == 216);

assert(isequal(Cfg.Atlas.RegionIndices(:), ...
    [1:108,136:243]'));

assert(isequal(size(Geometry.RegionDistances),[R,R]));

assert(all(isfinite(Geometry.RegionDistances(:))));

assert(numel(Geometry.HemiID) == R);

assert(all(ismember(Geometry.HemiID(:),[1,2])));


%% 2.3. Spectral cutoffs

KValues = Cfg.Filtering.KValues;

assert(isequal(KValues,[5:2:215,216]), ...
    'Unexpected historical spectral sampling.');

if ExecutionOpts.ValidationMode

    KValues = ExecutionOpts.KValues;
end

validateattributes(KValues,{'numeric'}, ...
    {'vector','real','finite','integer', ...
     'nonempty','>=',1,'<=',R});

KValues = double(KValues(:)');

assert(all(diff(KValues) > 0), ...
    'Spectral cutoffs must be strictly increasing.');

Cfg.Filtering.KValues = KValues;

NumK = numel(KValues);


%% 2.4. Functional data

Data = GSPTB_LoadPaper3Data(Cfg,Root);

S = Data.NumSubjects;

assert(Data.NumRegions == R);

if ~ExecutionOpts.ValidationMode

    assert(S == 875, ...
        'Unexpected production cohort size.');
end


%% 2.5. Reference structural connectivity

ReferenceProperty = 3;

AdjReference = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,ReferenceProperty);

% Preserve the historical double-precision convention.
AdjReference = cellfun(@double,AdjReference, ...
    'UniformOutput',false);


%% 2.6. Prediction partitions for Layer 3

Splits = [];

if ismember(3,ExecutionOpts.Layers)

    if ExecutionOpts.ValidationMode

        assert(isfield(ExecutionOpts,'Splits'), ...
            'Validation mode requires explicit splits.');

        Splits = ExecutionOpts.Splits;

    else

        Splits = GSPTB_LoadPredictionSplits( ...
            Cfg,Data,Root);
    end

    ValidateOuterSplits(Splits,Cfg,Data);
end


%% 2.7. Execution summary

fprintf('Paper 3 - Structure-function comparisons\n');

fprintf('========================================\n\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Selected layers: %s\n', ...
    mat2str(ExecutionOpts.Layers));

fprintf('Reference-ordered Hungarian: %d\n', ...
    ExecutionOpts.HungarianReferenceOrder);

fprintf('Validation mode: %d\n', ...
    ExecutionOpts.ValidationMode);

fprintf('Resume enabled: %d\n', ...
    ExecutionOpts.Resume);



%% 3. Execute the selected layers

for Layer = ExecutionOpts.Layers(:)'


    %% 3.1. Layer-specific configuration

    Spec = CreateLayerSpecification(Layer);

    Metadata = CreateMetadata( ...
        Layer,Spec,Cfg,Data,Geometry, ...
        ExecutionOpts,ReferenceProperty,Splits);

    File = fullfile(DataDirSave,sprintf( ...
        'Paper3_Layer%d_StructureFunction.mat',Layer));

    CheckpointFile = fullfile(DataDirSave,sprintf( ...
        'Paper3_Layer%d_StructureFunction_Checkpoint.mat', ...
        Layer));

    fprintf('\n========================================\n');

    fprintf('Layer %d: %s\n',Layer,Spec.Description);

    fprintf('========================================\n');

    LayerTimer = tic;


    %% 3.2. Check for completed results

    if ExecutionOpts.Resume && isfile(File)

        Loaded = load(File,'Out','Cfg','Metadata');

        ValidateArchiveMetadata( ...
            Loaded,Cfg,Metadata);

        assert(isfield(Loaded,'Out'), ...
            'Missing completed result structure.');

        ValidateCompletedOutput( ...
            Loaded.Out,Metadata);

        fprintf('Completed compatible archive found.\n');

        fprintf('Skipping Layer %d.\n',Layer);

        clear Loaded;

        continue;
    end


    %% 3.3. Execute the analysis

    if Layer == 3

        Out = RunPopulationComparison( ...
            Spec,Cfg,Data,Geometry,AdjReference, ...
            Splits,Metadata,ExecutionOpts, ...
            CheckpointFile);

    else

        Out = RunParticipantComparison( ...
            Layer,Spec,Cfg,Data,AdjReference, ...
            Metadata,ExecutionOpts,CheckpointFile);
    end


    %% 3.4. Save completed results

    ValidateCompletedOutput(Out,Metadata);

    SaveArchive(File,Out,Cfg,Metadata);

    % Remove the checkpoint only after successfully
    % saving the completed result archive.
    if isfile(CheckpointFile)

        delete(CheckpointFile);
    end

    fprintf('\nLayer %d completed in %.2f seconds.\n', ...
        Layer,toc(LayerTimer));

    fprintf('Results saved to:\n%s\n',File);

    clear Out;
end



%% 4. Final execution summary

fprintf('\n========================================\n');

fprintf('Structure-function analyses completed.\n');

fprintf('Total execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));

fprintf('========================================\n');



%% Local functions

function Spec = CreateLayerSpecification(Layer)
% Define the historical comparison conditions and their
% ordering for the selected methodological layer.

    Spec = struct();

    switch Layer

        case 2

            Spec.Description = ...
                'Structural connectivity properties';

            Spec.PropertyIndices = [1,5,6,7];

            Spec.ConditionNames = { ...
                'FiberCount', ...
                'MedianLength', ...
                'MedianFA', ...
                'MedianADC'};

        case 3

            Spec.Description = ...
                'Individualized versus population harmonics';

            Spec.PopulationMethods = [1,3];

            Spec.NumDistanceBins = 20;

            Spec.ConditionNames = { ...
                'AllEdges_AllValues', ...
                'ConsensusEdges_AllValues'};

        case 4

            Spec.Description = ...
                'Affinity graph construction';

            Spec.KernelNames = { ...
                'gaussian','cosine','spearman'};

            Spec.DensityLevels = [0.1,0.2,0.3,0.4];

            Spec.SparsificationTypes = {'knn','mst'};

            NumConditions = ...
                numel(Spec.KernelNames)* ...
                numel(Spec.DensityLevels)* ...
                numel(Spec.SparsificationTypes);

            Spec.ConditionNames = cell(1,NumConditions);

            c = 1;

            for ker = 1:numel(Spec.KernelNames)

                for d = 1:numel(Spec.DensityLevels)

                    for st = 1:numel( ...
                            Spec.SparsificationTypes)

                        Spec.ConditionNames{c} = sprintf( ...
                            '%s_%s_%g', ...
                            Spec.KernelNames{ker}, ...
                            Spec.SparsificationTypes{st}, ...
                            Spec.DensityLevels(d));

                        c = c+1;
                    end
                end
            end

        case 5

            Spec.Description = ...
                'Graph shift operators';

            Spec.GSONames = { ...
                'laplacian', ...
                'adjacency', ...
                'modularity', ...
                'diffusion', ...
                'diffusion', ...
                'diffusion'};

            Spec.AlphaLevels = [0,0,0,0,0.5,1];

            Spec.ConditionNames = { ...
                'Laplacian', ...
                'Adjacency', ...
                'Modularity', ...
                'Diffusion_0', ...
                'Diffusion_05', ...
                'Diffusion_1'};

        otherwise

            error('Unsupported methodological layer.');
    end

    Spec.NumConditions = numel(Spec.ConditionNames);
end



function Metadata = CreateMetadata( ...
    Layer,Spec,Cfg,Data,Geometry, ...
    ExecutionOpts,ReferenceProperty,Splits)
% Record the analysis configuration required to interpret
% results and verify checkpoint compatibility.

    Metadata = struct();

    Metadata.FormatVersion = 1;

    Metadata.Layer = Layer;

    Metadata.Specification = Spec;

    Metadata.SubjectIndices = Data.SubjectIndices(:);

    Metadata.RegionIndices = Geometry.RegionIndices(:);

    Metadata.NumSubjects = Data.NumSubjects;

    Metadata.NumRegions = Data.NumRegions;

    Metadata.KValues = Cfg.Filtering.KValues;

    Metadata.KValuesLow = Cfg.Filtering.KValues;

    Metadata.KValuesHigh = ...
        Data.NumRegions-Cfg.Filtering.KValues;

    Metadata.ReferenceProperty = ReferenceProperty;

    Metadata.SessionNames = {'REST1','REST2'};

    Metadata.DirectionNames = {'Low','High'};

    Metadata.ScrubbingThreshold = ...
        Cfg.Data.ScrubbingThreshold;

    Metadata.HungarianReferenceOrder = ...
        ExecutionOpts.HungarianReferenceOrder;

    Metadata.FCMask = 'offdiag';

    Metadata.RetainTerminalHighFC = true;

    Metadata.ValidationMode = ExecutionOpts.ValidationMode;

    if Layer == 3

        Metadata.ReferenceGraphOperator = ...
            'NormalizedLaplacian';

        Metadata.Splits = Splits;

        Metadata.RegionDistances = ...
            Geometry.RegionDistances;

        Metadata.HemiID = Geometry.HemiID;

    else

        Metadata.ReferenceGraphOperator = ...
            'GraphOperator_normalized';

        Metadata.Splits = [];
    end
end



function ValidateOuterSplits(Splits,Cfg,Data)
% Verify the outer training and test partitions used for
% population connectome construction.

    assert(isstruct(Splits) && isscalar(Splits));

    assert(isfield(Splits,'tt'));

    assert(isfield(Splits,'leftout'));

    assert(iscell(Splits.tt));

    assert(iscell(Splits.leftout));

    NumOuter = numel(Splits.tt);

    S = Data.NumSubjects;

    assert(NumOuter == Cfg.Prediction.NumOuterSplits);

    assert(numel(Splits.leftout) == NumOuter);

    for no = 1:NumOuter

        Train = PartitionIndices(Splits.tt{no},S);

        Test = PartitionIndices(Splits.leftout{no},S);

        assert(isempty(intersect(Train,Test)), ...
            'Overlapping outer partitions.');

        assert(isequal(sort([Train;Test]),(1:S)'), ...
            'Incomplete outer partition coverage.');

        if Cfg.Data.UseFamilyStructure

            CrossFamily = Data.FamilyKernel(Train,Test);

            assert(~any(CrossFamily(:)), ...
                'Family overlap between outer partitions.');
        end
    end
end



function Indices = PartitionIndices(Partition,S)
% Convert logical partition masks to participant indices
% while preserving the order of numeric index vectors.

    if islogical(Partition)

        assert(isvector(Partition));

        assert(numel(Partition) == S);


        Indices = find(Partition(:));

    else

        validateattributes(Partition,{'numeric'}, ...
            {'vector','real','finite','integer', ...
             'nonempty','>=',1,'<=',S});

        Indices = double(Partition(:));
    end

    assert(~isempty(Indices));

    assert(numel(unique(Indices)) == numel(Indices), ...
        'Repeated participant indices in a partition.');
end



function Out = RunParticipantComparison( ...
    Layer,Spec,Cfg,Data,AdjReference, ...
    Metadata,ExecutionOpts,CheckpointFile)
% Shared participant-wise structure-function analysis
% for Layers 2, 4 and 5.



    %% 1. Initialize the analysis

    S = Data.NumSubjects;

    R = Data.NumRegions;

    C = Spec.NumConditions;

    KValues = Cfg.Filtering.KValues;

    NK = numel(KValues);

    Out = InitializeOutput(Metadata);

    State = struct();

    State.Completed = false(S,1);

    State.Runtime = zeros(S,1);

    State.NumNonfiniteFC = zeros(S,1);



    %% 2. Restore a compatible checkpoint

    if ExecutionOpts.Resume && isfile(CheckpointFile)

        Loaded = load(CheckpointFile, ...
            'Out','State','Cfg','Metadata');

        ValidateArchiveMetadata(Loaded,Cfg,Metadata);

        assert(isfield(Loaded,'Out'));

        assert(isfield(Loaded,'State'));

        Out = Loaded.Out;

        State = Loaded.State;

        ValidateOutputDimensions(Out,Metadata);

        ValidateCompletionState(State,S);

        % Verify that incomplete participants have not
        % contributed to the saved result arrays.
        Pending = ~State.Completed;

        assert(all(isnan( ...
            Out.ProjectorLow(Pending,:,:)),'all'));

        assert(all(isnan( ...
            Out.ProjectorHigh(Pending,:,:)),'all'));

        assert(all(isnan( ...
            Out.HungarianPerHarmonic(Pending,:,:)),'all'));

        assert(all(isnan( ...
            Out.FCSimilarity(Pending,:,:,:,:)),'all'));

        fprintf('Resuming from %d/%d participants.\n', ...
            nnz(State.Completed),S);

        clear Loaded;
    end



    %% 3. Load alternative structural properties

    AdjAlternative = {};

    if Layer == 2 && any(~State.Completed)

        AdjAlternative = cell(S,C);

        for c = 1:C

            Current = GSPTB_LoadStructuralConnectivity( ...
                Cfg,Data,ExecutionOpts.Root, ...
                Spec.PropertyIndices(c));

            AdjAlternative(:,c) = cellfun( ...
                @double,Current(:), ...
                'UniformOutput',false);
        end

        clear Current;
    end



    %% 4. Structural comparison options

    StructuralOpts = struct();

    StructuralOpts.ConditionNames = ...
        Spec.ConditionNames;

    StructuralOpts.HungarianReferenceOrder = ...
        Metadata.HungarianReferenceOrder;



    %% 5. Participant-wise comparisons

    for s = 1:S

        if State.Completed(s)

            continue;
        end

        SubjectTimer = tic;

        fprintf('Layer %d: subject %d/%d (HCP %d)\n', ...
            Layer,s,S,Data.SubjectIndices(s));


        %% 5.1. Harmonic bases

        A = AdjReference{s};

        UBase = ComputeOperatorHarmonics( ...
            A,'normalized',0);

        UAlt = CreateAlternativeBases( ...
            Layer,Spec,A,AdjAlternative,s);

        % Preserve the historical additional first-subject
        % orthonormality check for Layer 2.
        if Layer == 2 && s == 1

            assert(norm(UBase'*UBase-eye(R),'fro') ...
                < 1e-8);

            for c = 1:C

                assert(norm( ...
                    UAlt{c}'*UAlt{c}-eye(R),'fro') ...
                    < 1e-8);
            end
        end


        %% 5.2. Structural comparisons

        Structural = GSPTB_CompareHarmonicBases( ...
            {UBase},UAlt,KValues,StructuralOpts);

        CurrentHungarian = ...
            permute(Structural.Hungarian,[1,3,2]);


        %% 5.3. Functional comparisons

        % Historical participant-wise analyses require
        % finite alternative filtered FC matrices.
        RequireFiniteAlternative = true;

        CurrentFC = ComputeParticipantFCSimilarity( ...
            UBase,UAlt,Data,s,KValues, ...
            Cfg.Data.ScrubbingThreshold, ...
            RequireFiniteAlternative);

        assert(isequal(size(CurrentFC), ...
            [1,2,2,NK,C]));


        %% 5.4. Store the completed participant

        Out.ProjectorLow(s,:,:) = ...
            Structural.ProjectorLow;

        Out.ProjectorHigh(s,:,:) = ...
            Structural.ProjectorHigh;

        Out.HungarianPerHarmonic(s,:,:) = ...
            CurrentHungarian;

        Out.FCSimilarity(s,:,:,:,:) = CurrentFC;

        State.NumNonfiniteFC(s) = ...
            nnz(~isfinite(CurrentFC));

        State.Runtime(s) = toc(SubjectTimer);

        State.Completed(s) = true;


        %% 5.5. Checkpoint

        if mod(nnz(State.Completed), ...
                ExecutionOpts.CheckpointEvery) == 0 || ...
                all(State.Completed)

            SaveCheckpoint(CheckpointFile, ...
                Out,State,Cfg,Metadata);
        end

        fprintf('  Completed in %.2f seconds.\n', ...
            State.Runtime(s));
    end



    %% 6. Finalize the analysis

    assert(all(State.Completed));

    % Empty complementary high-frequency subspace.
    Out.ProjectorHigh(:,KValues == R,:) = NaN;

    % Terminal high-pass FC similarities are deliberately
    % retained: both directions reconstruct the full basis.

    Out.Completed = State.Completed;

    Out.Runtime = State.Runtime;

    Out.NumNonfiniteFC = State.NumNonfiniteFC;

    fprintf('Nonfinite FC similarities: %d\n', ...
        sum(State.NumNonfiniteFC));
end



function UAlt = CreateAlternativeBases( ...
    Layer,Spec,A,AdjAlternative,s)
% Generate the alternative harmonic bases using the
% historical layer-specific structural conventions.

    C = Spec.NumConditions;

    UAlt = cell(1,C);



    %% 1. Structural connectivity properties

    if Layer == 2

        for c = 1:C

            UAlt{c} = ComputeOperatorHarmonics( ...
                AdjAlternative{s,c},'normalized',0);
        end



    %% 2. Affinity graph construction

    elseif Layer == 4

        c = 1;

        for ker = 1:numel(Spec.KernelNames)

            Aff = GSPTB_ComputeAffinityMatrix( ...
                A,Spec.KernelNames{ker});

            for d = 1:numel(Spec.DensityLevels)

                for st = 1:numel( ...
                        Spec.SparsificationTypes)

                    Adj = GSPTB_SparsifyAffinityMatrix( ...
                        Aff,Spec.DensityLevels(d), ...
                        Spec.SparsificationTypes{st});

                    UAlt{c} = ComputeOperatorHarmonics( ...
                        Adj,'normalized',0);

                    c = c+1;
                end
            end
        end

        assert(c == C+1);



    %% 3. Graph shift operators

    elseif Layer == 5

        for c = 1:C

            UAlt{c} = ComputeOperatorHarmonics( ...
                A,Spec.GSONames{c}, ...
                Spec.AlphaLevels(c));
        end

    else

        error('Unsupported participant-wise layer.');
    end
end



function U = ComputeOperatorHarmonics(A,Method,Alpha)
% Compute harmonics using the historical graph operator
% convention of Layers 2, 4 and 5.

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,Method,Alpha);

    U = GSPTB_ComputeSortedHarmonics(G,Info.Order);

    R = size(A,1);

    assert(isequal(size(U),[R,R]), ...
        'Invalid harmonic dimensions.');

    assert(all(isfinite(U(:))), ...
        'Nonfinite harmonics.');
end



function Out = RunPopulationComparison( ...
    Spec,Cfg,Data,Geometry,AdjReference, ...
    Splits,Metadata,ExecutionOpts,CheckpointFile)
% Split-wise comparison of individualized and population
% harmonic bases.
%
% Population connectomes are reconstructed exclusively
% from outer training participants.
%
% Comparisons are accumulated across held-out appearances
% in their original outer split order.



    %% 1. Initialize the analysis

    S = Data.NumSubjects;

    R = Data.NumRegions;

    C = Spec.NumConditions;

    KValues = Cfg.Filtering.KValues;

    NK = numel(KValues);

    NumOuter = numel(Splits.tt);

    Out = InitializeOutput(Metadata);

    State = struct();

    State.Completed = false(NumOuter,1);

    State.Runtime = zeros(NumOuter,1);

    State.NumNonfiniteFC = zeros(NumOuter,1);

    State.StructuralSum_Low = zeros(S,NK,C);

    State.StructuralSum_High = zeros(S,NK,C);

    State.HungarianSum = zeros(S,R,C);

    State.FunctionalSum = zeros(S,2,2,NK,C);

    State.StructuralCount = zeros(S,NK,C);

    State.HungarianCount = zeros(S,C);

    State.FunctionalCount = zeros(S,2,2,NK,C);



    %% 2. Restore a compatible checkpoint

    if ExecutionOpts.Resume && isfile(CheckpointFile)

        Loaded = load(CheckpointFile, ...
            'Out','State','Cfg','Metadata');

        ValidateArchiveMetadata(Loaded,Cfg,Metadata);

        assert(isfield(Loaded,'Out'));

        assert(isfield(Loaded,'State'));

        Out = Loaded.Out;

        State = Loaded.State;

        ValidateOutputDimensions(Out,Metadata);

        ValidateCompletionState(State,NumOuter);

        ValidatePopulationState( ...
            State,Splits,S,R,NK,C);

        fprintf('Resuming from %d/%d outer splits.\n', ...
            nnz(State.Completed),NumOuter);

        clear Loaded;
    end



    %% 3. Individualized harmonic bases

    UIndividual = cell(S,1);

    if any(~State.Completed)

        for s = 1:S

            L = GSPTB_ComputeNormalizedLaplacian( ...
                AdjReference{s});

            UIndividual{s} = ...
                GSPTB_ComputeSortedHarmonics(L);
        end

        fprintf('Individualized harmonic bases computed.\n');
    end



    %% 4. Structural comparison options

    StructuralOpts = struct();

    StructuralOpts.ConditionNames = ...
        Spec.ConditionNames;

    StructuralOpts.HungarianReferenceOrder = ...
        Metadata.HungarianReferenceOrder;

    HighValid = KValues < R;



    %% 5. Outer split comparisons

    for no = 1:NumOuter

        if State.Completed(no)

            continue;
        end

        SplitTimer = tic;

        fprintf('\nOuter split %d/%d\n',no,NumOuter);


        %% 5.1. Training and test partitions

        % Preserve the original representation of the
        % training partition for population construction.
        Train = Splits.tt{no};

        TestSubjects = PartitionIndices( ...
            Splits.leftout{no},S);

        NumTest = numel(TestSubjects);


        %% 5.2. Population harmonic bases

        UPopulation = cell(1,C);

        for c = 1:C

            APopulation = ...
                GSPTB_ComputePopulationConnectome( ...
                AdjReference,Train, ...
                Spec.PopulationMethods(c), ...
                Geometry.RegionDistances, ...
                Geometry.HemiID, ...
                Spec.NumDistanceBins);

            H = GSPTB_GetPopulationConnectomeHarmonics( ...
                APopulation);

            UPopulation{c} = H.U;
        end


        %% 5.3. Held-out participant comparisons

        NumNonfinite = 0;

        for ii = 1:NumTest

            s = TestSubjects(ii);

            fprintf('  Subject %d (%d/%d)\n', ...
                s,ii,NumTest);


            %% 5.3.1. Structural comparisons

            Structural = GSPTB_CompareHarmonicBases( ...
                UIndividual(s),UPopulation, ...
                KValues,StructuralOpts);

            CurrentHungarian = ...
                permute(Structural.Hungarian,[1,3,2]);


            %% 5.3.2. Functional comparisons

            % Preserve historical Layer 3 behavior:
            % nonfinite entries are handled by the FC
            % similarity computation, rather than rejected
            % at the filtered FC generation stage.
            RequireFiniteAlternative = false;

            CurrentFC = ComputeParticipantFCSimilarity( ...
                UIndividual{s},UPopulation,Data,s, ...
                KValues,Cfg.Data.ScrubbingThreshold, ...
                RequireFiniteAlternative);


            %% 5.3.3. Accumulate structural similarities

            State.StructuralSum_Low(s,:,:) = ...
                State.StructuralSum_Low(s,:,:) + ...
                Structural.ProjectorLow;

            State.StructuralCount(s,:,:) = ...
                State.StructuralCount(s,:,:) + 1;

            % The historical high-frequency sum excludes
            % the empty complementary subspace at K=R.
            State.StructuralSum_High(s,HighValid,:) = ...
                State.StructuralSum_High(s,HighValid,:) + ...
                Structural.ProjectorHigh(:,HighValid,:);

            % Hungarian ordering has already been corrected
            % before accumulation across outer splits.
            State.HungarianSum(s,:,:) = ...
                State.HungarianSum(s,:,:) + ...
                CurrentHungarian;

            State.HungarianCount(s,:) = ...
                State.HungarianCount(s,:) + 1;


            %% 5.3.4. Accumulate functional similarities

            % Preserve the historical unconditional count
            % increment and NaN propagation.
            State.FunctionalSum(s,:,:,:,:) = ...
                State.FunctionalSum(s,:,:,:,:) + ...
                CurrentFC;

            State.FunctionalCount(s,:,:,:,:) = ...
                State.FunctionalCount(s,:,:,:,:) + 1;

            NumNonfinite = NumNonfinite + ...
                nnz(~isfinite(CurrentFC));
        end


        %% 5.4. Mark the outer split as completed

        State.NumNonfiniteFC(no) = NumNonfinite;

        State.Runtime(no) = toc(SplitTimer);

        State.Completed(no) = true;


        %% 5.5. Checkpoint

        % Save only after all held-out participants in
        % the current outer split have been accumulated.
        if mod(nnz(State.Completed), ...
                ExecutionOpts.CheckpointEvery) == 0 || ...
                all(State.Completed)

            SaveCheckpoint(CheckpointFile, ...
                Out,State,Cfg,Metadata);
        end

        fprintf('Outer split completed in %.2f seconds.\n', ...
            State.Runtime(no));
    end



    %% 6. Finalize participant-level averages

    assert(all(State.Completed));

    ValidatePopulationState( ...
        State,Splits,S,R,NK,C);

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

    Out.Completed = State.Completed;

    Out.Runtime = State.Runtime;

    Out.NumNonfiniteFC = State.NumNonfiniteFC;

    fprintf('Nonfinite FC similarity contributions: %d\n', ...
        sum(State.NumNonfiniteFC));

    fprintf('Participants never appearing in test sets: %d\n', ...
        nnz(State.HungarianCount(:,1) == 0));
end



function Similarity = ComputeParticipantFCSimilarity( ...
    UBase,UAlt,Data,s,KValues,Threshold, ...
    RequireFiniteAlternative)
% Compute filtered FC similarities for one participant
% across all sessions, directions, cutoffs and conditions.
%
% Only the FC matrices corresponding to the current
% spectral cutoff are retained in memory.
%
% Double-precision FC storage preserves the historical
% structure-function comparison convention.



    %% 1. Initialize the output

    R = size(UBase,1);

    C = numel(UAlt);

    NK = numel(KValues);

    Similarity = nan(1,2,2,NK,C);



    %% 2. Spectral cutoff comparisons

    for k = 1:NK

        K = KValues(k);


        %% 2.1. Reference filtered FC

        FCBase = nan(R,R,1,2,2,1,1);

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
        end


        %% 2.2. Alternative filtered FC

        FCAlt = nan(R,R,1,2,2,1,C);

        for c = 1:C

            for session = 1:2

                if session == 1

                    X = Data.X_REST1{s};

                else

                    X = Data.X_REST2{s};
                end

                FD = Data.FramewiseDisplacement( ...
                    :,s,(session-1)*2+(1:2));

                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    UAlt{c},X,FD,K,Threshold);

                if RequireFiniteAlternative

                    assert(all(isfinite(FL(:))) && ...
                        all(isfinite(FH(:))), ...
                        ['Nonfinite FC: subject %d, ' ...
                         'session %d, K=%d, condition %d'], ...
                        s,session,K,c);
                end

                FCAlt(:,:,1,session,1,1,c) = FL;

                FCAlt(:,:,1,session,2,1,c) = FH;
            end
        end


        %% 2.3. FC similarity

        Current = GSPTB_ComputeFCSimilarity( ...
            FCBase,FCAlt,'offdiag');

        Similarity(:,:,:,k,:) = ...
            reshape(Current,1,2,2,1,C);
    end
end



function Out = InitializeOutput(Metadata)
% Allocate the historical result arrays and associated
% analysis metadata.

    S = Metadata.NumSubjects;

    R = Metadata.NumRegions;

    C = Metadata.Specification.NumConditions;

    NK = numel(Metadata.KValues);

    Out = struct();

    Out.KValues = Metadata.KValues;

    Out.KValuesLow = Metadata.KValuesLow;

    Out.KValuesHigh = Metadata.KValuesHigh;

    Out.ConditionNames = ...
        Metadata.Specification.ConditionNames;

    Out.ProjectorLow = nan(S,NK,C);

    Out.ProjectorHigh = nan(S,NK,C);

    Out.HungarianPerHarmonic = nan(S,R,C);

    Out.FCSimilarity = nan(S,2,2,NK,C);

    Out.SubjectIndices = Metadata.SubjectIndices;

    Out.RegionIndices = Metadata.RegionIndices;

    Out.HungarianReferenceOrder = ...
        Metadata.HungarianReferenceOrder;

    Out.Layer = Metadata.Layer;

    Spec = Metadata.Specification;

    switch Metadata.Layer

        case 2

            Out.PropertyIndices = Spec.PropertyIndices;

        case 3

            Out.PopulationMethods = Spec.PopulationMethods;

            Out.NumDistanceBins = Spec.NumDistanceBins;

        case 4

            Out.KernelNames = Spec.KernelNames;

            Out.DensityLevels = Spec.DensityLevels;

            Out.SparsificationTypes = ...
                Spec.SparsificationTypes;

        case 5

            Out.GSONames = Spec.GSONames;

            Out.AlphaLevels = Spec.AlphaLevels;
    end
end



function ValidateArchiveMetadata(Loaded,Cfg,Metadata)
% Reject incompatible or incomplete archive metadata.

    assert(isfield(Loaded,'Cfg'), ...
        'Missing archived configuration.');

    assert(isfield(Loaded,'Metadata'), ...
        'Missing archived analysis metadata.');

    assert(isequaln(Loaded.Cfg,Cfg), ...
        'Incompatible archived configuration.');

    assert(isequaln(Loaded.Metadata,Metadata), ...
        'Incompatible archived analysis metadata.');
end



function ValidateOutputDimensions(Out,Metadata)
% Verify the dimensions and identity metadata of the
% historical result arrays.

    S = Metadata.NumSubjects;

    R = Metadata.NumRegions;

    C = Metadata.Specification.NumConditions;

    NK = numel(Metadata.KValues);

    assert(isstruct(Out) && isscalar(Out), ...
        'Invalid archived output structure.');

    assert(isequal(size(Out.ProjectorLow), ...
        [S,NK,C]), ...
        'Invalid archived ProjectorLow dimensions.');

    assert(isequal(size(Out.ProjectorHigh), ...
        [S,NK,C]), ...
        'Invalid archived ProjectorHigh dimensions.');

    assert(isequal(size(Out.HungarianPerHarmonic), ...
        [S,R,C]), ...
        'Invalid archived HungarianPerHarmonic dimensions.');

    assert(isequal(size(Out.FCSimilarity), ...
        [S,2,2,NK,C]), ...
        'Invalid archived FCSimilarity dimensions.');

    assert(isequal(Out.KValues,Metadata.KValues), ...
        'Inconsistent archived spectral cutoffs.');

    assert(isequal(Out.KValuesLow,Metadata.KValuesLow), ...
        'Inconsistent archived low-frequency cutoffs.');

    assert(isequal(Out.KValuesHigh,Metadata.KValuesHigh), ...
        'Inconsistent archived high-frequency cutoffs.');

    assert(isequal(Out.ConditionNames, ...
        Metadata.Specification.ConditionNames), ...
        'Inconsistent archived condition names.');

    assert(isequal(Out.SubjectIndices, ...
        Metadata.SubjectIndices), ...
        'Inconsistent archived subject indices.');

    assert(isequal(Out.RegionIndices, ...
        Metadata.RegionIndices), ...
        'Inconsistent archived region indices.');

    assert(isequal(Out.HungarianReferenceOrder, ...
        Metadata.HungarianReferenceOrder), ...
        'Inconsistent archived Hungarian ordering.');

    assert(Out.Layer == Metadata.Layer, ...
        'Inconsistent archived layer identifier.');
end



function ValidateCompletionState(State,NumUnits)
% Verify checkpoint completion and runtime information.

    assert(isstruct(State) && isscalar(State));

    assert(islogical(State.Completed));

    assert(isequal(size(State.Completed),[NumUnits,1]));

    assert(isequal(size(State.Runtime),[NumUnits,1]));

    assert(all(isfinite(State.Runtime)));

    assert(all(State.Runtime >= 0));

    assert(isequal(size(State.NumNonfiniteFC), ...
        [NumUnits,1]));

    assert(all(isfinite(State.NumNonfiniteFC)));

    assert(all(State.NumNonfiniteFC >= 0));

    assert(all(mod(State.NumNonfiniteFC,1) == 0));

    % Completed units must form a contiguous prefix.
    Expected = false(NumUnits,1);

    Expected(1:nnz(State.Completed)) = true;

    assert(isequal(State.Completed,Expected), ...
        'Noncontiguous checkpoint completion state.');

    assert(all(State.Runtime(~State.Completed) == 0));

    assert(all(State.NumNonfiniteFC(~State.Completed) == 0));
end



function ValidatePopulationState( ...
    State,Splits,S,R,NK,C)
% Verify the accumulated population comparison state
% against the completed outer prediction partitions.

    assert(isequal(size(State.StructuralSum_Low), ...
        [S,NK,C]));

    assert(isequal(size(State.StructuralSum_High), ...
        [S,NK,C]));

    assert(isequal(size(State.HungarianSum), ...
        [S,R,C]));

    assert(isequal(size(State.FunctionalSum), ...
        [S,2,2,NK,C]));

    assert(isequal(size(State.StructuralCount), ...
        [S,NK,C]));

    assert(isequal(size(State.HungarianCount), ...
        [S,C]));

    assert(isequal(size(State.FunctionalCount), ...
        [S,2,2,NK,C]));

    ExpectedCount = zeros(S,1);

    for no = find(State.Completed(:))'

        Test = PartitionIndices(Splits.leftout{no},S);

        ExpectedCount(Test) = ExpectedCount(Test)+1;
    end

    ExpectedHungarian = repmat(ExpectedCount,1,C);

    ExpectedStructural = repmat( ...
        reshape(ExpectedCount,S,1,1),1,NK,C);

    ExpectedFunctional = repmat( ...
        reshape(ExpectedCount,S,1,1,1,1), ...
        1,2,2,NK,C);

    assert(isequal(State.HungarianCount, ...
        ExpectedHungarian), ...
        'Inconsistent Hungarian appearance counts.');

    assert(isequal(State.StructuralCount, ...
        ExpectedStructural), ...
        'Inconsistent structural appearance counts.');

    assert(isequal(State.FunctionalCount, ...
        ExpectedFunctional), ...
        'Inconsistent functional appearance counts.');

    % Participants not yet evaluated must have zero
    % accumulated sums.
    Unobserved = ExpectedCount == 0;

    assert(all(State.StructuralSum_Low( ...
        Unobserved,:,:) == 0,'all'));

    assert(all(State.StructuralSum_High( ...
        Unobserved,:,:) == 0,'all'));

    assert(all(State.HungarianSum( ...
        Unobserved,:,:) == 0,'all'));

    assert(all(State.FunctionalSum( ...
        Unobserved,:,:,:,:) == 0,'all'));
end



function ValidateCompletedOutput(Out,Metadata)
% Verify that a final archive contains a completed
% analysis with the expected result organization.

    ValidateOutputDimensions(Out,Metadata);

    if Metadata.Layer == 3

        NumUnits = numel(Metadata.Splits.tt);

    else

        NumUnits = Metadata.NumSubjects;
    end

    assert(islogical(Out.Completed));

    assert(isequal(size(Out.Completed),[NumUnits,1]));

    assert(all(Out.Completed));

    assert(isequal(size(Out.Runtime),[NumUnits,1]));

    assert(all(isfinite(Out.Runtime)));

    assert(all(Out.Runtime >= 0));

    assert(isequal(size(Out.NumNonfiniteFC), ...
        [NumUnits,1]));

    assert(all(isfinite(Out.NumNonfiniteFC)));

    assert(all(Out.NumNonfiniteFC >= 0));

    assert(all(mod(Out.NumNonfiniteFC,1) == 0));

    % The terminal complementary projector is undefined.
    Terminal = Metadata.KValues == Metadata.NumRegions;

    assert(all(isnan( ...
        Out.ProjectorHigh(:,Terminal,:)),'all'));

    if Metadata.Layer == 3

        S = Metadata.NumSubjects;

        C = Metadata.Specification.NumConditions;

        ExpectedCount = zeros(S,1);

        for no = 1:NumUnits

            Test = PartitionIndices( ...
                Metadata.Splits.leftout{no},S);

            ExpectedCount(Test) = ...
                ExpectedCount(Test)+1;
        end

        assert(isequal(Out.TestAppearanceCount, ...
            repmat(ExpectedCount,1,C)), ...
            'Incorrect final test appearance counts.');
    end
end



function SaveCheckpoint(File,Out,State,Cfg,Metadata)
% Save an intermediate checkpoint through a temporary
% file in the same directory.

    TemporaryFile = [File,'.tmp.mat'];

    save(TemporaryFile, ...
        'Out','State','Cfg','Metadata','-v7.3');

    [Success,Message] = movefile( ...
        TemporaryFile,File,'f');

    assert(Success, ...
        'Checkpoint replacement failed: %s',Message);
end



function SaveArchive(File,Out,Cfg,Metadata)
% Save a completed result archive through a temporary
% file in the same directory.

    TemporaryFile = [File,'.tmp.mat'];

    save(TemporaryFile, ...
        'Out','Cfg','Metadata','-v7.3');

    [Success,Message] = movefile( ...
        TemporaryFile,File,'f');

    assert(Success, ...
        'Result archive replacement failed: %s',Message);
end