%% Script_Statistics
%
% Description
% -----------
% Execute the statistical analyses for Paper 3 using
% completed behavioral prediction and structure-
% function result archives.
%
% The script performs:
%
%   1. Computational archive inventory construction.
%   2. Global prediction archive verification.
%   3. Structure-function archive verification.
%   4. Layer-specific behavioral statistics.
%   5. Structure-function statistical summaries.
%   6. Cross-layer prediction curve consolidation.
%   7. Joint-session multidimensional scaling.
%   8. Integrated and extended forest statistics.
%   9. Statistical output and manifest generation.
%
% Notes
% -----
%   - Computational input archives are never modified.
%   - Statistical computations are delegated to the
%     corresponding validated functions.
%   - Actual prediction partition identity is verified
%     across all requested behavioral archives.
%   - Optional Layer 3 extensions are not included.
%   - Figure generation is performed separately.
%   - No statistical checkpointing is implemented.
%   - Integrated analyses require their dependencies
%     to be generated during the current execution.
%
% Dependencies
% ------------
%   GSPTB_Paper3Config
%   Paper3_ValidateStatisticalInputs
%   Paper3_StatisticsLayer1 through Layer7
%   Paper3_SummarizeStructureFunction
%   Paper3_ConsolidatePredictionCurves
%   Paper3_EmbedPredictionCurves
%   Paper3_StatisticsIntegrated



%% 1. User-defined execution settings

if ~exist('ExecutionOpts','var')

    clear;
    clc;

    ExecutionOpts = struct();
end

ScriptPath = mfilename('fullpath');

RepositoryRoot = fileparts(fileparts(ScriptPath));

Defaults = struct();

Defaults.Root = RepositoryRoot;

Defaults.DataDirLoad = ...
    fullfile(RepositoryRoot,'Results');

Defaults.DataDirSave = ...
    fullfile(RepositoryRoot,'Statistics');

Defaults.Layers = 1:7;

Defaults.StructureFunctionLayers = 2:5;

Defaults.RunCrossLayer = true;

Defaults.RunIntegrated = true;

Defaults.NumSpectralPositions = 100;

Defaults.ReferenceTolerance = 1e-6;

Defaults.EmbeddingMethods = {'mad','spearman'};

Defaults.ValidationMode = false;

Fields = fieldnames(Defaults);

for f = 1:numel(Fields)

    Field = Fields{f};

    if ~isfield(ExecutionOpts,Field)

        ExecutionOpts.(Field) = Defaults.(Field);
    end
end

Root = ExecutionOpts.Root;

DataDirLoad = ExecutionOpts.DataDirLoad;

DataDirSave = ExecutionOpts.DataDirSave;

addpath(genpath(fullfile(Root,'src')));

addpath(fullfile(Root,'config'));

Cfg = GSPTB_Paper3Config();

Alpha = Cfg.Statistics.Alpha;

MinAbsDeltaAUC = Cfg.Statistics.MinAbsDeltaAUC;

ExecutionOpts = ValidateExecutionOptions(ExecutionOpts);

Layers = ExecutionOpts.Layers;

SFLayers = ExecutionOpts.StructureFunctionLayers;

StartTime = datetime('now');

TotalTimer = tic;

fprintf('Paper 3 statistical analyses\n\n');

fprintf('Computational inputs: %s\n',DataDirLoad);

fprintf('Statistical outputs: %s\n',DataDirSave);

fprintf('Alpha: %.4g\n',Alpha);

fprintf('Minimum absolute delta AUC: %.4g\n\n', ...
    MinAbsDeltaAUC);



%% 2. Construct the computational archive inventory


%% 2.1. Common reference archive

ReferenceName = ...
    'Paper3_Property_NormalizedFiberDensity.mat';


%% 2.2. Behavioral prediction archives

PredictionFiles = cell(7,1);

% Layer 1: atlas resolution and coverage.

PredictionFiles{1} = cell(4,2);

for sc = 1:4

    PredictionFiles{1}{sc,1} = sprintf( ...
        'Paper3_Scale%d.mat',sc);

    PredictionFiles{1}{sc,2} = sprintf( ...
        'Paper3_Scale%d_WithSC.mat',sc);
end

% Layer 2: structural connectivity properties.

PredictionFiles{2} = { ...
    'Paper3_Property_FiberCount.mat'; ...
    ReferenceName; ...
    'Paper3_Property_MedianLength.mat'; ...
    'Paper3_Property_MedianFA.mat'; ...
    'Paper3_Property_MedianADC.mat'};

% Layer 3: harmonic basis construction.

PredictionFiles{3} = { ...
    ReferenceName; ...
    'Paper3_Population_AllEdges_AllValues.mat'; ...
    'Paper3_Population_ConsensusEdges_AllValues.mat'; ...
    'Paper3_ShuffledIndividual_Realization01.mat'};

% Layer 4: affinity graph construction.

Kernels = {'cosine','gaussian','spearman'};

Methods = {'knn','mst'};

Densities = [10,20,30,40];

PredictionFiles{4} = cell(25,1);

PredictionFiles{4}{1} = ReferenceName;

c = 1;

for g = 1:numel(Kernels)

    for m = 1:numel(Methods)

        for q = 1:numel(Densities)

            c = c+1;

            PredictionFiles{4}{c} = sprintf( ...
                'Paper3_Aff_%s_%s_%02d.mat', ...
                Kernels{g},Methods{m},Densities(q));
        end
    end
end

% Layer 5: graph shift operators.

PredictionFiles{5} = { ...
    'Paper3_GSO_Normalized.mat'; ...
    'Paper3_GSO_Laplacian.mat'; ...
    'Paper3_GSO_Adjacency.mat'; ...
    'Paper3_GSO_Modularity.mat'; ...
    'Paper3_GSO_Diffusion_0.mat'; ...
    'Paper3_GSO_Diffusion_05.mat'; ...
    'Paper3_GSO_Diffusion_1.mat'};

% Layer 6: spectral filtering.

PredictionFiles{6} = { ...
    ReferenceName; ...
    'Paper3_Filter_Layer6A.mat'};

% Layer 7: output feature representation.

PredictionFiles{7} = {'Paper3_Layer7.mat'};


%% 2.3. Structure-function archives

StructureFunctionFiles = cell(7,1);

for L = 2:5

    StructureFunctionFiles{L} = sprintf( ...
        'Paper3_Layer%d_StructureFunction.mat',L);
end


%% 2.4. Required archive inventory

% The common reference is required even when only
% a subset of the analyses is requested.

RequiredPredictionFiles = {ReferenceName};

for L = Layers

    RequiredPredictionFiles = [ ...
        RequiredPredictionFiles; ...
        PredictionFiles{L}(:)];
end

RequiredPredictionFiles = unique( ...
    RequiredPredictionFiles,'stable');

RequiredSFFiles = StructureFunctionFiles(SFLayers);

RequiredSFFiles = RequiredSFFiles(:);

RequiredFiles = [ ...
    RequiredPredictionFiles;RequiredSFFiles];

NumPredictionFiles = numel(RequiredPredictionFiles);

NumSFFiles = numel(RequiredSFFiles);

NumInputFiles = numel(RequiredFiles);

InputInventory = BuildInputInventory( ...
    DataDirLoad,RequiredFiles,NumPredictionFiles);

fprintf('Required prediction archives: %d\n', ...
    NumPredictionFiles);

fprintf('Required structure-function archives: %d\n\n', ...
    NumSFFiles);



%% 3. Global prediction archive verification

VerificationTimer = tic;

ReferenceArchive = LoadPredictionArchive( ...
    DataDirLoad,ReferenceName);

ReferenceInfo = Paper3_ValidateStatisticalInputs( ...
    ReferenceArchive);

ReferenceSubjects = ReferenceInfo.SubjectIndices(:);

ReferenceRegions = ...
    ReferenceArchive.Cfg.Atlas.RegionIndices(:);

ReferenceK = ReferenceArchive.Results.KValues(:);

ReferenceSplits = ReferenceArchive.PredOpts.Splits;

if ~ExecutionOpts.ValidationMode

    assert(ReferenceInfo.NumSubjects == ...
        numel(Cfg.Data.ToLoad), ...
        'Unexpected participant count.');

    % Verify the configured participant selection.
    % ToLoad contains positional indices, not HCP IDs.

    assert(isequal( ...
        ReferenceArchive.Cfg.Data.ToLoad(:), ...
        Cfg.Data.ToLoad(:)), ...
        'Unexpected participant selection.');

    % Verify uniqueness of the actual participant IDs.
    
    assert(numel(unique(ReferenceSubjects)) == ...
        ReferenceInfo.NumSubjects, ...
        'Duplicate participant identities.');
    
        assert(ReferenceInfo.NumSplits == ...
            Cfg.Prediction.NumOuterSplits, ...
            'Unexpected number of prediction splits.');
    
        assert(ReferenceInfo.NumInnerFolds == ...
            Cfg.Prediction.NumInnerFolds, ...
            'Unexpected number of inner folds.');
end

PredictionVerification = table( ...
    string(RequiredPredictionFiles), ...
    false(NumPredictionFiles,1), ...
    false(NumPredictionFiles,1), ...
    zeros(NumPredictionFiles,1), ...
    zeros(NumPredictionFiles,1), ...
    'VariableNames',{ ...
    'Filename','ArchiveVerified','PairingVerified', ...
    'NumSubjects','NumSplits'});

fprintf('Verifying behavioral prediction archives...\n');

for a = 1:NumPredictionFiles

    Filename = RequiredPredictionFiles{a};

    if strcmp(Filename,ReferenceName)

        Info = ReferenceInfo;

        % The reference archive was independently
        % validated above and defines the partitions.

        PairingVerified = true;

    else

        Archive = LoadPredictionArchive( ...
            DataDirLoad,Filename);

        try

            Info = Paper3_ValidateStatisticalInputs( ...
                ReferenceArchive,Archive);

        catch ME

            error('Paper3:IncompatiblePredictionArchive', ...
                'Archive %s is incompatible:\n%s', ...
                Filename,ME.message);
        end

        PairingVerified = Info.PairingVerified;

        clear Archive;
    end

    assert(PairingVerified);

    PredictionVerification.ArchiveVerified(a) = true;

    PredictionVerification.PairingVerified(a) = ...
        PairingVerified;

    PredictionVerification.NumSubjects(a) = ...
        Info.NumSubjects;

    PredictionVerification.NumSplits(a) = ...
        Info.NumSplits;

    fprintf('  [%02d/%02d] %s\n', ...
        a,NumPredictionFiles,Filename);
end

assert(all(PredictionVerification.ArchiveVerified));

assert(all(PredictionVerification.PairingVerified));

fprintf('\nActual prediction partition identity verified.\n');



%% 4. Global structure-function archive verification

SFVerification = table( ...
    SFLayers(:),string(RequiredSFFiles), ...
    false(NumSFFiles,1), ...
    false(NumSFFiles,1), ...
    false(NumSFFiles,1), ...
    false(NumSFFiles,1), ...
    false(NumSFFiles,1), ...
    false(NumSFFiles,1), ...
    'VariableNames',{ ...
    'Layer','Filename','SubjectsVerified', ...
    'RegionsVerified','SpectralCutoffsVerified', ...
    'ProcessingVerified','PartitionsApplicable', ...
    'PartitionsVerified'});

fprintf('\nVerifying structure-function archives...\n');

for a = 1:NumSFFiles

    L = SFLayers(a);

    Filename = RequiredSFFiles{a};

    Archive = LoadSFArchive(DataDirLoad,Filename);

    Meta = Archive.Metadata;

    assert(Meta.Layer == L, ...
        'Incorrect structure-function layer: %s.', ...
        Filename);

    assert(isequal(Meta.SubjectIndices(:), ...
        ReferenceSubjects), ...
        'Incompatible structure-function participants.');

    assert(isequal(Meta.RegionIndices(:), ...
        ReferenceRegions), ...
        'Incompatible structure-function regions.');

    assert(isequal(Meta.KValues(:),ReferenceK), ...
        'Incompatible structure-function cutoffs.');

    assert(isequal(Meta.SessionNames(:), ...
        ReferenceInfo.SessionNames(:)), ...
        'Incompatible structure-function sessions.');

    assert(isequal(lower(string(Meta.DirectionNames(:))), ...
        lower(string(ReferenceInfo.DirectionNames(:)))), ...
        'Incompatible structure-function directions.');

    assert(isequal(Meta.ScrubbingThreshold, ...
        ReferenceArchive.Cfg.Data.ScrubbingThreshold), ...
        'Incompatible structure-function scrubbing.');

    assert(isequal(Archive.Cfg.Data.TR, ...
        ReferenceArchive.Cfg.Data.TR), ...
        'Incompatible structure-function TR.');

    assert(isequal(Archive.Cfg.Tasks, ...
        ReferenceArchive.Cfg.Tasks), ...
        'Incompatible acquisition conventions.');

    SFVerification.SubjectsVerified(a) = true;

    SFVerification.RegionsVerified(a) = true;

    SFVerification.SpectralCutoffsVerified(a) = true;

    SFVerification.ProcessingVerified(a) = true;

    if L == 3

        SFVerification.PartitionsApplicable(a) = true;

        VerifyOuterPartitions( ...
            ReferenceSplits,Meta.Splits, ...
            ReferenceInfo.NumSubjects);

        SFVerification.PartitionsVerified(a) = true;
    end

    fprintf('  [%02d/%02d] %s\n', ...
        a,NumSFFiles,Filename);

    clear Archive Meta;
end

VerificationTime = toc(VerificationTimer);

fprintf('\nGlobal verification completed in %.4f seconds.\n', ...
    VerificationTime);



%% 5. Initialize statistical outputs

LayerStats = cell(7,1);

StructureFunctionStats = cell(4,1);

Consolidated = [];

Embedding = cell( ...
    numel(ExecutionOpts.EmbeddingMethods),1);

Integrated = [];

LayerRuntime = nan(7,1);

SFRuntime = nan(4,1);

ConsolidationRuntime = NaN;

EmbeddingRuntime = nan( ...
    numel(ExecutionOpts.EmbeddingMethods),1);

IntegratedRuntime = NaN;



%% 6. Layer-specific behavioral statistics

fprintf('\nComputing behavioral prediction statistics...\n');

for L = Layers

    CurrentTimer = tic;

    Archives = LoadPredictionArchives( ...
        DataDirLoad,PredictionFiles{L});

    switch L

        case 1

            LayerStats{L} = ...
                Paper3_StatisticsLayer1( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 2

            LayerStats{L} = ...
                Paper3_StatisticsLayer2( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 3

            LayerStats{L} = ...
                Paper3_StatisticsLayer3( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 4

            LayerStats{L} = ...
                Paper3_StatisticsLayer4( ...
                Archives{1},Archives(2:end), ...
                Alpha,MinAbsDeltaAUC);

        case 5

            LayerStats{L} = ...
                Paper3_StatisticsLayer5( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 6

            LayerStats{L} = ...
                Paper3_StatisticsLayer6( ...
                Archives{1},Archives{2}, ...
                Alpha,MinAbsDeltaAUC);

        case 7

            LayerStats{L} = ...
                Paper3_StatisticsLayer7( ...
                Archives{1},Alpha,MinAbsDeltaAUC);
    end

    assert(LayerStats{L}.Metadata.Layer == L);

    LayerRuntime(L) = toc(CurrentTimer);

    fprintf('  Layer %d: %.4f seconds\n', ...
        L,LayerRuntime(L));

    clear Archives;
end



%% 7. Structure-function statistical summaries

fprintf('\nComputing structure-function summaries...\n');

for L = SFLayers

    CurrentTimer = tic;

    Archive = LoadSFArchive( ...
        DataDirLoad,StructureFunctionFiles{L});

    StructureFunctionStats{L-1} = ...
        Paper3_SummarizeStructureFunction(Archive);

    assert(StructureFunctionStats{L-1}.Metadata.Layer ...
        == L);

    SFRuntime(L-1) = toc(CurrentTimer);

    fprintf('  Layer %d: %.4f seconds\n', ...
        L,SFRuntime(L-1));

    clear Archive;
end



%% 8. Cross-layer prediction curve analysis

if ExecutionOpts.RunCrossLayer


    %% 8.1. Consolidate prediction curves

    fprintf('\nConsolidating prediction curves...\n');

    CurrentTimer = tic;

    Consolidated = Paper3_ConsolidatePredictionCurves( ...
        LayerStats, ...
        ExecutionOpts.NumSpectralPositions, ...
        ExecutionOpts.ReferenceTolerance);

    ConsolidationRuntime = toc(CurrentTimer);

    fprintf('  Retained configurations: %d\n', ...
        Consolidated.NumConfigurations);

    fprintf('  Common spectral positions: %d\n', ...
        Consolidated.NumSpectralPositions);

    fprintf('  Maximum reference discrepancy: %.12g\n', ...
        max(Consolidated.ReferenceVerification. ...
        MaxAbsoluteDifference));

    fprintf('  Consolidation runtime: %.4f seconds\n', ...
        ConsolidationRuntime);


    %% 8.2. Joint-session multidimensional scaling

    fprintf('\nComputing prediction curve embeddings...\n');

    for m = 1:numel(ExecutionOpts.EmbeddingMethods)

        Method = ExecutionOpts.EmbeddingMethods{m};

        CurrentTimer = tic;

        Embedding{m} = Paper3_EmbedPredictionCurves( ...
            Consolidated.Curves, ...
            Consolidated.ConfigurationMetadata, ...
            Method);

        EmbeddingRuntime(m) = toc(CurrentTimer);

        fprintf('  %s: %.4f seconds\n', ...
            upper(Method),EmbeddingRuntime(m));
    end
end



%% 9. Integrated and extended forest statistics

if ExecutionOpts.RunIntegrated

    fprintf('\nComputing integrated statistics...\n');

    CurrentTimer = tic;

    Integrated = Paper3_StatisticsIntegrated( ...
        LayerStats,StructureFunctionStats);

    assert(Integrated.Verification.Passed);

    IntegratedRuntime = toc(CurrentTimer);

    fprintf('  Integrated forest rows: %d\n', ...
        height(Integrated.ForestSummary));

    fprintf('  Extended behavioral rows: %d\n', ...
        height(Integrated.ExtendedBehaviorForest));

    fprintf('  Integrated runtime: %.4f seconds\n', ...
        IntegratedRuntime);
end



%% 10. Verify input inventory stability

% Detect changes to input archive sizes or modification
% dates between initialization and output generation.
%
% This is an execution consistency check, not a
% cryptographic verification of file contents.

FinalInputInventory = BuildInputInventory( ...
    DataDirLoad,RequiredFiles,NumPredictionFiles);

assert(isequaln(InputInventory,FinalInputInventory), ...
    'Computational inputs changed during execution.');



%% 11. Prepare execution manifest

Manifest = struct();

Manifest.FormatVersion = 1;

Manifest.StartTime = StartTime;

Manifest.MATLABVersion = version;

Manifest.Platform = computer;

Manifest.ExecutionOpts = ExecutionOpts;

Manifest.Configuration = Cfg;

Manifest.ReferenceArchive = ReferenceName;

Manifest.SubjectIndices = ReferenceSubjects;

Manifest.NumSubjects = ReferenceInfo.NumSubjects;

Manifest.NumSplits = ReferenceInfo.NumSplits;

Manifest.NumInnerFolds = ReferenceInfo.NumInnerFolds;

Manifest.Resampling = ReferenceInfo.CorrectionInfo;

Manifest.InputInventory = InputInventory;

Manifest.PredictionVerification = ...
    PredictionVerification;

Manifest.StructureFunctionVerification = ...
    SFVerification;

Manifest.ActualPredictionPartitionsVerified = ...
    all(PredictionVerification.PairingVerified);

Manifest.Layer3SFPartitionsVerified = ...
    any(SFVerification.PartitionsApplicable & ...
    SFVerification.PartitionsVerified);

Manifest.NumPredictionArchives = NumPredictionFiles;

Manifest.NumStructureFunctionArchives = NumSFFiles;

Manifest.Alpha = Alpha;

Manifest.MinAbsDeltaAUC = MinAbsDeltaAUC;

Manifest.NumHypothesesByLayer = nan(7,1);

for L = Layers

    Manifest.NumHypothesesByLayer(L) = ...
        numel(LayerStats{L}.Tests.Results);
end

Manifest.NumHypotheses = sum( ...
    Manifest.NumHypothesesByLayer,'omitnan');

Manifest.NumCorrectionFamilies = numel(Layers);

Manifest.Runtime = struct();

Manifest.Runtime.Verification = VerificationTime;

Manifest.Runtime.LayerStatistics = LayerRuntime;

Manifest.Runtime.StructureFunctionStatistics = SFRuntime;

Manifest.Runtime.Consolidation = ConsolidationRuntime;

Manifest.Runtime.Embedding = EmbeddingRuntime;

Manifest.Runtime.Integrated = IntegratedRuntime;

Manifest.Consolidation = [];

Manifest.Integrated = [];

if ExecutionOpts.RunCrossLayer

    Manifest.Consolidation = Consolidated.Metadata;
end

if ExecutionOpts.RunIntegrated

    Manifest.Integrated = Integrated.Metadata;
end

Manifest.Notes = { ...
    'Only explicitly requested analyses were executed.'; ...
    'All dependencies were generated in this execution.'; ...
    'No previously saved statistical outputs were loaded.'; ...
    'Computational input archives were not modified.'; ...
    'Input stability checked using size and modification date.'; ...
    'No additional statistical inference was performed.'; ...
    'No figures were generated.'};



%% 12. Save statistical outputs

% All requested numerical analyses have now completed.
% No statistical outputs were written before this point.

if ~isfolder(DataDirSave)

    mkdir(DataDirSave);
end

OutputNames = strings(0,1);

fprintf('\nSaving statistical outputs...\n');


%% 12.1. Behavioral prediction statistics

for L = Layers

    Filename = sprintf( ...
        'Paper3_Layer%d_Statistics.mat',L);

    Stats = LayerStats{L};

    SaveStatisticalArchive( ...
        fullfile(DataDirSave,Filename), ...
        'Stats',Stats);

    OutputNames(end+1,1) = string(Filename);

    fprintf('  %s\n',Filename);
end


%% 12.2. Structure-function statistical summaries

for L = SFLayers

    Filename = sprintf( ...
        'Paper3_Layer%d_StructureFunction_Statistics.mat',L);

    Stats = StructureFunctionStats{L-1};

    SaveStatisticalArchive( ...
        fullfile(DataDirSave,Filename), ...
        'Stats',Stats);

    OutputNames(end+1,1) = string(Filename);

    fprintf('  %s\n',Filename);
end


%% 12.3. Consolidation and embedding

if ExecutionOpts.RunCrossLayer

    Filename = 'Paper3_ConsolidatedPredictionCurves.mat';

    SaveStatisticalArchive( ...
        fullfile(DataDirSave,Filename), ...
        'Out',Consolidated);

    OutputNames(end+1,1) = string(Filename);

    fprintf('  %s\n',Filename);

    for m = 1:numel(ExecutionOpts.EmbeddingMethods)

        Method = upper(ExecutionOpts.EmbeddingMethods{m});

        if strcmp(Method,'SPEARMAN')

            Method = 'Spearman';
        end

        Filename = sprintf( ...
            'Paper3_PredictionCurveEmbedding_%s.mat',Method);

        SaveStatisticalArchive( ...
            fullfile(DataDirSave,Filename), ...
            'Out',Embedding{m});

        OutputNames(end+1,1) = string(Filename);

        fprintf('  %s\n',Filename);
    end
end


%% 12.4. Integrated statistics

if ExecutionOpts.RunIntegrated

    Filename = 'Paper3_Integrated_Statistics.mat';

    SaveStatisticalArchive( ...
        fullfile(DataDirSave,Filename), ...
        'Stats',Integrated);

    OutputNames(end+1,1) = string(Filename);

    fprintf('  %s\n',Filename);
end


%% 12.5. Execution manifest

Manifest.OutputFiles = OutputNames;

Manifest.NumStatisticalOutputs = numel(OutputNames);

Manifest.NumOutputFiles = numel(OutputNames)+1;

Manifest.ManifestFilename = ...
    'Paper3_Statistics_Manifest.mat';

Manifest.EndTime = datetime('now');

Manifest.Runtime.Total = toc(TotalTimer);

Manifest.Completed = true;

SaveStatisticalArchive( ...
    fullfile(DataDirSave,Manifest.ManifestFilename), ...
    'Manifest',Manifest);

fprintf('  %s\n',Manifest.ManifestFilename);



%% 13. Final execution summary

fprintf('\n');

fprintf('=============================================\n');

fprintf('Paper 3 statistical execution summary\n');

fprintf('=============================================\n\n');

fprintf('Participants: %d\n',Manifest.NumSubjects);

fprintf('Prediction splits: %d\n',Manifest.NumSplits);

fprintf('Prediction archives verified: %d\n', ...
    Manifest.NumPredictionArchives);

fprintf('Structure-function archives verified: %d\n', ...
    Manifest.NumStructureFunctionArchives);

fprintf('Behavioral layers analyzed: %d\n',numel(Layers));

fprintf('Structure-function layers analyzed: %d\n', ...
    numel(SFLayers));

fprintf('Primary hypotheses: %d\n', ...
    Manifest.NumHypotheses);

fprintf('Holm correction families: %d\n', ...
    Manifest.NumCorrectionFamilies);

fprintf('Output files: %d\n',Manifest.NumOutputFiles);

fprintf('Total runtime: %.4f seconds\n', ...
    Manifest.Runtime.Total);

fprintf('\nAll requested statistical analyses completed.\n');



function Opts = ValidateExecutionOptions(Opts)
% Validate execution settings and dependencies.



    %% 1. Directory settings

    assert(isfolder(Opts.Root), ...
        'Repository root does not exist.');

    assert(isfolder(Opts.DataDirLoad), ...
        'Computational input directory does not exist.');

    assert(isfolder(fullfile(Opts.Root,'src')));

    assert(isfolder(fullfile(Opts.Root,'config')));

    % Resolve existing directories and their aliases.

    InputPath = char(java.io.File( ...
        Opts.DataDirLoad).getCanonicalPath());

    OutputPath = char(java.io.File( ...
        Opts.DataDirSave).getCanonicalPath());

    assert(~strcmpi(InputPath,OutputPath), ...
        'Input and output directories must differ.');

    Opts.DataDirLoad = InputPath;

    Opts.DataDirSave = OutputPath;



    %% 2. Requested layers

    assert(isnumeric(Opts.Layers) && ...
        (isvector(Opts.Layers) || isempty(Opts.Layers)));

    assert(all(ismember(Opts.Layers,1:7)));

    assert(numel(unique(Opts.Layers)) == ...
        numel(Opts.Layers));

    assert(isnumeric(Opts.StructureFunctionLayers) && ...
        (isvector(Opts.StructureFunctionLayers) || ...
        isempty(Opts.StructureFunctionLayers)));

    assert(all(ismember( ...
        Opts.StructureFunctionLayers,2:5)));

    assert(numel(unique(Opts.StructureFunctionLayers)) ...
        == numel(Opts.StructureFunctionLayers));

    Opts.Layers = sort(Opts.Layers(:)');

    Opts.StructureFunctionLayers = ...
        sort(Opts.StructureFunctionLayers(:)');

    assert(~isempty(Opts.Layers) || ...
        ~isempty(Opts.StructureFunctionLayers), ...
        'No statistical analyses were requested.');



    %% 3. Execution flags

    Flags = { ...
        'RunCrossLayer','RunIntegrated','ValidationMode'};

    for f = 1:numel(Flags)

        Value = Opts.(Flags{f});

        assert(islogical(Value) && isscalar(Value), ...
            'Execution flags must be logical scalars.');
    end



    %% 4. Integrated analysis dependencies

    if Opts.RunCrossLayer || Opts.RunIntegrated

        assert(isequal(Opts.Layers,1:7), ...
            ['Cross-layer and integrated analyses ', ...
            'require all seven behavioral layers.']);
    end

    if Opts.RunIntegrated

        assert(isequal(Opts.StructureFunctionLayers,2:5), ...
            ['Integrated statistics require all four ', ...
            'structure-function layers.']);
    end



    %% 5. Consolidation and embedding settings

    validateattributes(Opts.NumSpectralPositions, ...
        {'numeric'},{'scalar','integer','finite','>=',2});

    validateattributes(Opts.ReferenceTolerance, ...
        {'numeric'},{'scalar','real','finite','nonnegative'});

    Methods = lower(string(Opts.EmbeddingMethods));

    assert(isvector(Methods));

    assert(all(ismember(Methods,["mad","spearman"])));

    assert(numel(unique(Methods)) == numel(Methods));

    if Opts.RunCrossLayer

        assert(~isempty(Methods), ...
            'At least one embedding method is required.');
    end

    Opts.EmbeddingMethods = cellstr(Methods(:)');
end



function Inventory = BuildInputInventory( ...
    DataDir,Files,NumPredictionFiles)
% Construct an explicit computational input inventory.

    N = numel(Files);

    Filename = string(Files(:));

    Path = strings(N,1);

    ArchiveType = repmat("StructureFunction",N,1);

    ArchiveType(1:NumPredictionFiles) = "Prediction";

    NumBytes = zeros(N,1);

    Modified = zeros(N,1);

    for a = 1:N

        File = fullfile(DataDir,Files{a});

        assert(isfile(File), ...
            'Required computational archive missing: %s.', ...
            File);

        Details = dir(File);

        assert(isscalar(Details) && ~Details.isdir);

        Path(a) = string(File);

        NumBytes(a) = Details.bytes;

        Modified(a) = Details.datenum;
    end

    Inventory = table( ...
        Filename,Path,ArchiveType,NumBytes,Modified);
end



function Archive = LoadPredictionArchive(DataDir,Filename)
% Load the variables required by the statistical
% prediction archive interface.

    File = fullfile(DataDir,Filename);

    Archive = load(File,'Results','PredOpts','Cfg');

    assert(all(isfield(Archive, ...
        {'Results','PredOpts','Cfg'})), ...
        'Incomplete prediction archive: %s.',Filename);
end



function Archives = LoadPredictionArchives(DataDir,Files)
% Load one layer's archives while preserving the
% dimensions and ordering of its file inventory.

    Archives = cell(size(Files));

    for a = 1:numel(Files)

        Archives{a} = LoadPredictionArchive( ...
            DataDir,Files{a});
    end
end



function Archive = LoadSFArchive(DataDir,Filename)
% Load the variables required by the structure-
% function statistical interface.

    File = fullfile(DataDir,Filename);

    Archive = load(File,'Out','Cfg','Metadata');

    assert(all(isfield(Archive, ...
        {'Out','Cfg','Metadata'})), ...
        'Incomplete structure-function archive: %s.', ...
        Filename);
end



function VerifyOuterPartitions(A,B,S)
% Verify actual outer training and test membership.
%
% Partition order is preserved across resampling
% splits. Within a partition, membership rather than
% participant ordering is compared.
%
% Inner partitions are not used to construct the
% population harmonics in the structure-function
% analysis.

    assert(isstruct(A) && isscalar(A));

    assert(isstruct(B) && isscalar(B));

    assert(all(isfield(A,{'tt','leftout'})));

    assert(all(isfield(B,{'tt','leftout'})));

    M = numel(A.tt);

    assert(numel(A.leftout) == M);

    assert(numel(B.tt) == M);

    assert(numel(B.leftout) == M);

    for m = 1:M

        TrainA = NormalizePartition(A.tt{m},S);

        TestA = NormalizePartition(A.leftout{m},S);

        TrainB = NormalizePartition(B.tt{m},S);

        TestB = NormalizePartition(B.leftout{m},S);

        assert(isequal(TrainA,TrainB), ...
            'Incompatible outer training split %d.',m);

        assert(isequal(TestA,TestB), ...
            'Incompatible outer test split %d.',m);
    end
end



function Indices = NormalizePartition(Value,S)
% Convert a logical mask or numeric participant
% index vector into sorted partition membership.

    assert(isvector(Value) && ~isempty(Value));

    if islogical(Value)

        assert(numel(Value) == S);

        Indices = find(Value(:));

    else

        validateattributes(Value,{'numeric'}, ...
            {'real','finite','integer','positive','<=',S});

        Indices = double(Value(:));
    end

    assert(~isempty(Indices));

    assert(numel(unique(Indices)) == numel(Indices));

    Indices = sort(Indices);
end



function SaveStatisticalArchive(File,VariableName,Value)
% Save one statistical output through a temporary
% MAT file in the destination directory.
%
% An existing output is replaced only after the
% temporary file has been written successfully.

    Payload = struct();

    Payload.(VariableName) = Value;

    Directory = fileparts(File);

    TemporaryFile = [tempname(Directory),'.mat'];

    Cleanup = onCleanup( ...
        @() DeleteTemporaryFile(TemporaryFile));

    save(TemporaryFile,'-struct','Payload','-v7.3');

    [Success,Message] = movefile( ...
        TemporaryFile,File,'f');

    assert(Success, ...
        'Statistical archive replacement failed: %s', ...
        Message);

    clear Cleanup;
end



function DeleteTemporaryFile(File)
% Remove an incomplete temporary output if present.

    if isfile(File)

        delete(File);
    end
end