%% Validate_Statistics
%
% Description
% -----------
% Validate the complete Paper 3 statistical
% orchestration pipeline using completed
% computational result archives.
%
% All execution tests are performed in an isolated
% temporary workspace. Original computational and
% statistical archives are not modified.
%
% The validation addresses:
%
%   1. Complete execution and output inventory.
%   2. Execution manifest and global metadata.
%   3. Behavioral statistics equivalence.
%   4. Structure-function statistics equivalence.
%   5. Prediction curve consolidation equivalence.
%   6. Prediction curve embedding equivalence.
%   7. Integrated statistics equivalence.
%   8. Computational input preservation.
%   9. Deterministic repeated execution.
%  10. Partial behavioral execution.
%  11. Partial structure-function execution.
%  12. Invalid options and dependencies.
%  13. Missing and incomplete archives.
%  14. Participant identity incompatibility.
%  15. Outer partition incompatibility.
%  16. Inner partition incompatibility.
%  17. Covariate incompatibility.
%  18. Structure-function metadata incompatibility.
%  19. Structure-function partition incompatibility.
%  20. Existing statistical output preservation.
%
% Dependencies
% ------------
%   Script_Statistics
%   GSPTB_Paper3Config
%   Paper3 statistical analysis functions
%
% Notes
% -----
% Completed computational archives are required.
% Reduced-cohort archives may be used, provided
% they satisfy all statistical input requirements.
%
% See also
% --------
%   Script_Statistics
%   Validate_StatisticsIntegrated
%   Validate_ConsolidatePredictionCurves



%% 1. Initialization

clear;
clc;

TotalTimer = tic;

ScriptPath = mfilename('fullpath');

Root = fileparts(fileparts(ScriptPath));

addpath(genpath(fullfile(Root,'src')));

addpath(fullfile(Root,'config'));

ValidationOpts = struct();

ValidationOpts.Root = Root;

addpath(fullfile(Root,'validation'));

ValidationOpts.DataDirLoad = [];

ValidationOpts.KeepTemporaryFiles = false;

ValidationOpts.Tolerance = 1e-12;

Cfg = GSPTB_Paper3Config();

Alpha = Cfg.Statistics.Alpha;

MinAbsDeltaAUC = Cfg.Statistics.MinAbsDeltaAUC;

Descriptions = [ ...
    "Complete execution and output inventory"; ...
    "Execution manifest and global metadata"; ...
    "Behavioral statistics direct-call equivalence"; ...
    "Structure-function direct-call equivalence"; ...
    "Prediction curve consolidation equivalence"; ...
    "Prediction curve embedding equivalence"; ...
    "Integrated statistics equivalence"; ...
    "Computational input preservation"; ...
    "Deterministic repeated execution"; ...
    "Partial behavioral execution"; ...
    "Partial structure-function execution"; ...
    "Invalid execution options and dependencies"; ...
    "Missing and incomplete archives"; ...
    "Participant identity incompatibility"; ...
    "Outer partition incompatibility"; ...
    "Inner partition incompatibility"; ...
    "Covariate incompatibility"; ...
    "Structure-function metadata incompatibility"; ...
    "Structure-function partition incompatibility"; ...
    "Existing statistical output preservation"];

N = numel(Descriptions);

Report = table( ...
    (1:N)',Descriptions,false(N,1), ...
    false(N,1),zeros(N,1),zeros(N,1), ...
    'VariableNames',{ ...
    'Test','Description','Executed','Passed', ...
    'NumChecks','MaxError'});



%% 2. Construct isolated validation workspace

%% 2. Construct isolated validation workspace

Workspace = tempname;

mkdir(Workspace);

Cleanup = onCleanup(@() CleanupWorkspace( ...
    Workspace,ValidationOpts.KeepTemporaryFiles));

SourceDir = fullfile(Workspace,'SyntheticSource');

InputDir = fullfile(Workspace,'Computational');

OutputDir = fullfile(Workspace,'Statistics');

mkdir(InputDir);

mkdir(OutputDir);

% Generate a complete and mutually compatible set
% of synthetic computational archives.

fprintf('Generating synthetic computational archives...\n');

GenerationTimer = tic;

GeneratedFiles = ...
    Generate_StatisticsValidationArchives(SourceDir);

GenerationTime = toc(GenerationTimer);

assert(numel(GeneratedFiles) == 53, ...
    'Unexpected number of synthetic archives.');

ValidationOpts.DataDirLoad = SourceDir;

fprintf('Generated archives: %d\n', ...
    numel(GeneratedFiles));

fprintf('Archive generation time: %.4f seconds\n\n', ...
    GenerationTime);

[PredictionFiles,SFFiles] = BuildInventory();

RequiredFiles = {};

for L = 1:7

    RequiredFiles = [ ...
        RequiredFiles;PredictionFiles{L}(:)];
end

RequiredFiles = unique(RequiredFiles,'stable');

NumPredictionFiles = numel(RequiredFiles);

RequiredFiles = [RequiredFiles;SFFiles(:)];

NumInputs = numel(RequiredFiles);

fprintf('Statistical orchestration validation\n\n');

fprintf('Prediction archives: %d\n', ...
    NumPredictionFiles);

fprintf('Structure-function archives: %d\n', ...
    numel(SFFiles));

fprintf('Temporary workspace: %s\n\n',Workspace);

for a = 1:NumInputs

    Source = fullfile( ...
        ValidationOpts.DataDirLoad,RequiredFiles{a});

    Destination = fullfile( ...
        InputDir,RequiredFiles{a});

    assert(isfile(Source), ...
        'Required validation archive missing: %s',Source);

    [Success,Message] = copyfile(Source,Destination);

    assert(Success,'%s',Message);
end

OriginalInventory = SnapshotFiles( ...
    ValidationOpts.DataDirLoad,RequiredFiles);

InputInventory = SnapshotFiles( ...
    InputDir,RequiredFiles);

Opts = struct();

Opts.Root = Root;

Opts.DataDirLoad = InputDir;

Opts.DataDirSave = OutputDir;

Opts.Layers = 1:7;

Opts.StructureFunctionLayers = 2:5;

Opts.RunCrossLayer = true;

Opts.RunIntegrated = true;

Opts.NumSpectralPositions = 100;

Opts.ReferenceTolerance = 1e-6;

Opts.EmbeddingMethods = {'mad','spearman'};

Opts.ValidationMode = true;



%% 3. Test 01: Complete execution

InitialTimer = tic;

RunStatistics(Opts);

InitialTime = toc(InitialTimer);

ExpectedOutputs = BuildOutputInventory();

Actual = dir(fullfile(OutputDir,'*.mat'));

assert(isequal(sort(string({Actual.name})'), ...
    sort(string(ExpectedOutputs(:)))));

assert(numel(Actual) == 16);

for a = 1:numel(ExpectedOutputs)

    File = fullfile(OutputDir,ExpectedOutputs{a});

    Variables = whos('-file',File);

    assert(numel(Variables) == 1);

    if contains(ExpectedOutputs{a},'Manifest')

        ExpectedVariable = 'Manifest';

    elseif contains(ExpectedOutputs{a},'Embedding') || ...
            contains(ExpectedOutputs{a},'Consolidated')

        ExpectedVariable = 'Out';

    else

        ExpectedVariable = 'Stats';
    end

    assert(strcmp(Variables.name,ExpectedVariable));
end

fprintf('Initial full execution: %.4f seconds\n', ...
    InitialTime);

Report = ReportPass(Report,1,18,0);



%% 4. Test 02: Execution manifest

A = load(fullfile(OutputDir, ...
    'Paper3_Statistics_Manifest.mat'),'Manifest');

Manifest = A.Manifest;

assert(Manifest.Completed);

assert(Manifest.FormatVersion == 1);

assert(Manifest.NumPredictionArchives == ...
    NumPredictionFiles);

assert(Manifest.NumStructureFunctionArchives == 4);

assert(Manifest.NumOutputFiles == 16);

assert(Manifest.NumStatisticalOutputs == 15);

assert(Manifest.NumHypotheses == 176);

assert(Manifest.NumCorrectionFamilies == 7);

assert(isequal(Manifest.NumHypothesesByLayer(:), ...
    [28;16;8;20;24;32;48]));

assert(Manifest.ActualPredictionPartitionsVerified);

assert(Manifest.Layer3SFPartitionsVerified);

assert(all(Manifest.PredictionVerification. ...
    ArchiveVerified));

assert(all(Manifest.PredictionVerification. ...
    PairingVerified));

assert(all(Manifest.StructureFunctionVerification. ...
    SubjectsVerified));

assert(all(Manifest.StructureFunctionVerification. ...
    RegionsVerified));

assert(all(Manifest.StructureFunctionVerification. ...
    SpectralCutoffsVerified));

assert(all(Manifest.StructureFunctionVerification. ...
    ProcessingVerified));

assert(Manifest.Alpha == Alpha);

assert(Manifest.MinAbsDeltaAUC == MinAbsDeltaAUC);

assert(Manifest.EndTime >= Manifest.StartTime);

assert(Manifest.Runtime.Total >= 0);

assert(height(Manifest.InputInventory) == NumInputs);

assert(isequal(sort(Manifest.OutputFiles(:)), ...
    sort(string(ExpectedOutputs(1:end-1)))));

fprintf('Participants: %d\n',Manifest.NumSubjects);

fprintf('Resampling splits: %d\n',Manifest.NumSplits);

Report = ReportPass(Report,2,23,0);



%% 5. Test 03: Behavioral statistics equivalence

LayerStats = cell(7,1);

Checks = 0;

for L = 1:7

    Archives = LoadArchives( ...
        InputDir,PredictionFiles{L});

    switch L

        case 1

            Direct = Paper3_StatisticsLayer1( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 2

            Direct = Paper3_StatisticsLayer2( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 3

            Direct = Paper3_StatisticsLayer3( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 4

            Direct = Paper3_StatisticsLayer4( ...
                Archives{1},Archives(2:end), ...
                Alpha,MinAbsDeltaAUC);

        case 5

            Direct = Paper3_StatisticsLayer5( ...
                Archives,Alpha,MinAbsDeltaAUC);

        case 6

            Direct = Paper3_StatisticsLayer6( ...
                Archives{1},Archives{2}, ...
                Alpha,MinAbsDeltaAUC);

        case 7

            Direct = Paper3_StatisticsLayer7( ...
                Archives{1},Alpha,MinAbsDeltaAUC);
    end

    Filename = sprintf( ...
        'Paper3_Layer%d_Statistics.mat',L);

    A = load(fullfile(OutputDir,Filename),'Stats');

    assert(isequaln(A.Stats,Direct), ...
        'Layer %d direct-call equivalence failed.',L);

    LayerStats{L} = Direct;

    Checks = Checks+numel(fieldnames(Direct));

    fprintf('Layer %d: exact agreement.\n',L);

    clear Archives Direct A;
end

Report = ReportPass(Report,3,Checks,0);



%% 6. Test 04: Structure-function equivalence

SFStats = cell(4,1);

Checks = 0;

for L = 2:5

    Archive = load(fullfile( ...
        InputDir,SFFiles{L-1}), ...
        'Out','Cfg','Metadata');

    Direct = Paper3_SummarizeStructureFunction(Archive);

    Filename = sprintf( ...
        'Paper3_Layer%d_StructureFunction_Statistics.mat',L);

    A = load(fullfile(OutputDir,Filename),'Stats');

    assert(isequaln(A.Stats,Direct));

    SFStats{L-1} = Direct;

    Checks = Checks+numel(fieldnames(Direct));

    fprintf('Structure-function Layer %d: exact.\n',L);

    clear Archive Direct A;
end

Report = ReportPass(Report,4,Checks,0);



%% 7. Test 05: Consolidation equivalence

Consolidated = Paper3_ConsolidatePredictionCurves( ...
    LayerStats,Opts.NumSpectralPositions, ...
    Opts.ReferenceTolerance);

A = load(fullfile(OutputDir, ...
    'Paper3_ConsolidatedPredictionCurves.mat'),'Out');

assert(isequaln(A.Out,Consolidated));

assert(Consolidated.NumConfigurations == 55);

assert(Consolidated.NumSpectralPositions == 100);

Report = ReportPass(Report,5, ...
    numel(fieldnames(Consolidated))+2,0);



%% 8. Test 06: Embedding equivalence

Methods = {'mad','spearman'};

Files = { ...
    'Paper3_PredictionCurveEmbedding_MAD.mat'; ...
    'Paper3_PredictionCurveEmbedding_Spearman.mat'};

Checks = 0;

for m = 1:2

    Direct = Paper3_EmbedPredictionCurves( ...
        Consolidated.Curves, ...
        Consolidated.ConfigurationMetadata, ...
        Methods{m});

    A = load(fullfile(OutputDir,Files{m}),'Out');

    assert(isequaln(A.Out,Direct));

    Checks = Checks+numel(fieldnames(Direct));

    fprintf('%s embedding: exact agreement.\n', ...
        upper(Methods{m}));
end

Report = ReportPass(Report,6,Checks,0);



%% 9. Test 07: Integrated statistics equivalence

Integrated = Paper3_StatisticsIntegrated( ...
    LayerStats,SFStats);

A = load(fullfile(OutputDir, ...
    'Paper3_Integrated_Statistics.mat'),'Stats');

assert(isequaln(A.Stats,Integrated));

assert(height(Integrated.ForestSummary) == 56);

assert(height(Integrated.ExtendedBehaviorForest) ...
    == 108);

assert(Integrated.Verification.Passed);

Report = ReportPass(Report,7, ...
    numel(fieldnames(Integrated))+3,0);



%% 10. Test 08: Computational input preservation

Current = SnapshotFiles(InputDir,RequiredFiles);

assert(isequaln(Current,InputInventory));

Current = SnapshotFiles( ...
    ValidationOpts.DataDirLoad,RequiredFiles);

assert(isequaln(Current,OriginalInventory));

Report = ReportPass(Report,8,2*NumInputs,0);



%% 11. Test 09: Deterministic repeated execution

RepeatDir = fullfile(Workspace,'Repeat');

RepeatOpts = Opts;

RepeatOpts.DataDirSave = RepeatDir;

RunStatistics(RepeatOpts);

Checks = 0;

for a = 1:numel(ExpectedOutputs)-1

    A = load(fullfile(OutputDir,ExpectedOutputs{a}));

    B = load(fullfile(RepeatDir,ExpectedOutputs{a}));

    assert(isequaln(A,B), ...
        'Repeated execution differs for %s.', ...
        ExpectedOutputs{a});

    Checks = Checks+1;
end

fprintf('All 15 numerical archives reproduced exactly.\n');

Report = ReportPass(Report,9,Checks,0);



%% 12. Test 10: Partial behavioral execution

Partial = Opts;

Partial.DataDirSave = fullfile( ...
    Workspace,'PartialBehavior');

Partial.Layers = 2;

Partial.StructureFunctionLayers = [];

Partial.RunCrossLayer = false;

Partial.RunIntegrated = false;

RunStatistics(Partial);

Files = dir(fullfile(Partial.DataDirSave,'*.mat'));

assert(numel(Files) == 2);

A = load(fullfile(Partial.DataDirSave, ...
    'Paper3_Layer2_Statistics.mat'),'Stats');

assert(isequaln(A.Stats,LayerStats{2}));

A = load(fullfile(Partial.DataDirSave, ...
    'Paper3_Statistics_Manifest.mat'),'Manifest');

assert(A.Manifest.NumHypotheses == 16);

assert(A.Manifest.NumCorrectionFamilies == 1);

assert(A.Manifest.NumPredictionArchives == 5);

assert(A.Manifest.NumStructureFunctionArchives == 0);

assert(A.Manifest.NumOutputFiles == 2);

Report = ReportPass(Report,10,7,0);



%% 13. Test 11: Partial structure-function execution

Partial = Opts;

Partial.DataDirSave = fullfile( ...
    Workspace,'PartialSF');

Partial.Layers = [];

Partial.StructureFunctionLayers = 3;

Partial.RunCrossLayer = false;

Partial.RunIntegrated = false;

RunStatistics(Partial);

Files = dir(fullfile(Partial.DataDirSave,'*.mat'));

assert(numel(Files) == 2);

A = load(fullfile(Partial.DataDirSave, ...
    'Paper3_Layer3_StructureFunction_Statistics.mat'), ...
    'Stats');

assert(isequaln(A.Stats,SFStats{2}));

A = load(fullfile(Partial.DataDirSave, ...
    'Paper3_Statistics_Manifest.mat'),'Manifest');

assert(A.Manifest.NumHypotheses == 0);

assert(A.Manifest.NumCorrectionFamilies == 0);

assert(A.Manifest.NumPredictionArchives == 1);

assert(A.Manifest.NumStructureFunctionArchives == 1);

assert(A.Manifest.Layer3SFPartitionsVerified);

Report = ReportPass(Report,11,7,0);



%% 14. Test 12: Invalid execution options

Rejected = 0;

NumCases = 12;

for k = 1:NumCases

    Invalid = Opts;

    Invalid.DataDirSave = fullfile( ...
        Workspace,sprintf('InvalidOptions_%02d',k));

    switch k

        case 1

            Invalid.Layers = 1:6;

        case 2

            Invalid.StructureFunctionLayers = 2:4;

        case 3

            Invalid.Layers = [1:7,7];

        case 4

            Invalid.StructureFunctionLayers = [2:5,5];

        case 5

            Invalid.Layers = 1:8;

        case 6

            Invalid.RunCrossLayer = 1;

        case 7

            Invalid.NumSpectralPositions = 1;

        case 8

            Invalid.ReferenceTolerance = -1;

        case 9

            Invalid.EmbeddingMethods = {'unknown'};

        case 10

            Invalid.EmbeddingMethods = {'mad','mad'};

        case 11

            Invalid.DataDirSave = InputDir;

        case 12

            Invalid.Layers = [];

            Invalid.StructureFunctionLayers = [];

            Invalid.RunCrossLayer = false;

            Invalid.RunIntegrated = false;
    end

    ExpectFailure(@() RunStatistics(Invalid));

    Rejected = Rejected+1;

    if k ~= 11

        AssertNoOutputs(Invalid.DataDirSave);
    end
end

fprintf('Invalid options rejected: %d/%d\n', ...
    Rejected,NumCases);

Report = ReportPass(Report,12,23,0);



%% 15. Test 13: Missing and incomplete archives

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidArchive');

Filename = PredictionFiles{2}{1};

File = fullfile(InputDir,Filename);

Backup = [File,'.backup'];

movefile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

Dummy = true;

save(File,'Dummy');

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

clear Restore;

Report = ReportPass(Report,13,4,0);



%% 16. Test 14: Participant identity incompatibility

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidSubjects');

File = fullfile(InputDir,PredictionFiles{2}{1});

Backup = [File,'.backup'];

copyfile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

A = load(File);

A.Results.SubjectIndices = ...
    A.Results.SubjectIndices(end:-1:1);

save(File,'-struct','A','-v7.3');

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

clear Restore A;

Report = ReportPass(Report,14,2,0);



%% 17. Test 15: Outer partition incompatibility

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidOuter');

File = fullfile(InputDir,PredictionFiles{2}{1});

Backup = [File,'.backup'];

copyfile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

A = load(File);

Before = A.PredOpts.Splits;

After = ExchangeOuterSplits(Before);

assert(~isequaln(Before,After));

A.PredOpts.Splits = After;

save(File,'-struct','A','-v7.3');

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

clear Restore A Before After;

Report = ReportPass(Report,15,3,0);



%% 18. Test 16: Inner partition incompatibility

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidInner');

File = fullfile(InputDir,PredictionFiles{2}{1});

Backup = [File,'.backup'];

copyfile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

A = load(File);

Before = A.PredOpts.Splits;

After = ExchangeInnerFolds(Before);

assert(~isequaln(Before,After));

A.PredOpts.Splits = After;

save(File,'-struct','A','-v7.3');

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

clear Restore A Before After;

Report = ReportPass(Report,16,3,0);



%% 19. Test 17: Covariate incompatibility

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidCovariate');

File = fullfile(InputDir,PredictionFiles{2}{1});

Backup = [File,'.backup'];

copyfile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

A = load(File);

A.PredOpts.Covariate_REST1(1) = ...
    A.PredOpts.Covariate_REST1(1)+0.01;

save(File,'-struct','A','-v7.3');

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

clear Restore A;

Report = ReportPass(Report,17,2,0);



%% 20. Test 18: Structure-function incompatibility

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidSF');

Checks = 0;

File = fullfile(InputDir,SFFiles{1});

Backup = [File,'.backup'];

copyfile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

for k = 1:5

    A = load(Backup,'-mat');

    switch k

        case 1

            A.Metadata.SubjectIndices = ...
                A.Metadata.SubjectIndices(end:-1:1);

        case 2

            A.Metadata.RegionIndices = ...
                A.Metadata.RegionIndices(end:-1:1);

        case 3

            A.Metadata.KValues(1) = ...
                A.Metadata.KValues(1)+1;

        case 4

            A.Metadata.ScrubbingThreshold = ...
                A.Metadata.ScrubbingThreshold+0.1;

        case 5

            A.Metadata.SessionNames = ...
                A.Metadata.SessionNames(end:-1:1);
    end

    save(File,'-struct','A','-v7.3');

    ExpectFailure(@() RunStatistics(Invalid));

    AssertNoOutputs(Invalid.DataDirSave);

    Checks = Checks+2;
end

clear Restore A;

Report = ReportPass(Report,18,Checks,0);



%% 21. Test 19: Structure-function partitions

Invalid = Opts;

Invalid.DataDirSave = fullfile( ...
    Workspace,'InvalidSFPartitions');

File = fullfile(InputDir,SFFiles{2});

Backup = [File,'.backup'];

copyfile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

A = load(File);

Before = A.Metadata.Splits;

After = ExchangeOuterSplits(Before);

assert(~isequaln(Before,After));

A.Metadata.Splits = After;

save(File,'-struct','A','-v7.3');

ExpectFailure(@() RunStatistics(Invalid));

AssertNoOutputs(Invalid.DataDirSave);

clear Restore A Before After;

Report = ReportPass(Report,19,3,0);



%% 22. Test 20: Existing output preservation

Before = SnapshotFiles(OutputDir,ExpectedOutputs);

Invalid = Opts;

File = fullfile(InputDir,PredictionFiles{2}{1});

Backup = [File,'.backup'];

movefile(File,Backup);

Restore = onCleanup(@() RestoreArchive(File,Backup));

ExpectFailure(@() RunStatistics(Invalid));

After = SnapshotFiles(OutputDir,ExpectedOutputs);

assert(isequaln(Before,After));

clear Restore;

% Confirm that the original source archives remain
% unchanged throughout the complete validation.

Current = SnapshotFiles( ...
    ValidationOpts.DataDirLoad,RequiredFiles);

assert(isequaln(Current,OriginalInventory));

Report = ReportPass(Report,20,NumInputs+17,0);



%% 23. Final validation summary

TotalTime = toc(TotalTimer);

fprintf('\n');

fprintf('=============================================\n');

fprintf('Statistical orchestration validation summary\n');

fprintf('=============================================\n\n');

disp(Report);

fprintf('Mandatory tests passed: %d/%d\n', ...
    nnz(Report.Passed),N);

fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Report.Passed),nnz(Report.Executed));

fprintf('Total recorded checks: %d\n', ...
    sum(Report.NumChecks));

fprintf('Maximum numerical error: %.12g\n', ...
    max(Report.MaxError));

fprintf('Initial full execution: %.4f seconds\n', ...
    InitialTime);

fprintf('Total validation runtime: %.4f seconds\n', ...
    TotalTime);

assert(all(Report.Passed));

fprintf('\n');

fprintf('All statistical orchestration tests passed.\n');

clear Cleanup;



function RunStatistics(Opts)
% Execute the actual orchestration script in an
% isolated function workspace.

    ExecutionOpts = Opts;

    run(fullfile(Opts.Root, ...
        'scripts','Script_Statistics.m'));
end



function [P,SF] = BuildInventory()
% Independently enumerate required computational
% archives.

    Reference = ...
        'Paper3_Property_NormalizedFiberDensity.mat';

    P = cell(7,1);

    P{1} = cell(4,2);

    for sc = 1:4

        P{1}{sc,1} = sprintf( ...
            'Paper3_Scale%d.mat',sc);

        P{1}{sc,2} = sprintf( ...
            'Paper3_Scale%d_WithSC.mat',sc);
    end

    P{2} = { ...
        'Paper3_Property_FiberCount.mat'; ...
        Reference; ...
        'Paper3_Property_MedianLength.mat'; ...
        'Paper3_Property_MedianFA.mat'; ...
        'Paper3_Property_MedianADC.mat'};

    P{3} = { ...
        Reference; ...
        'Paper3_Population_AllEdges_AllValues.mat'; ...
        'Paper3_Population_ConsensusEdges_AllValues.mat'; ...
        'Paper3_ShuffledIndividual_Realization01.mat'};

    P{4} = {Reference};

    Kernels = {'cosine','gaussian','spearman'};

    Methods = {'knn','mst'};

    for g = 1:3

        for m = 1:2

            for q = [10,20,30,40]

                P{4}{end+1,1} = sprintf( ...
                    'Paper3_Aff_%s_%s_%02d.mat', ...
                    Kernels{g},Methods{m},q);
            end
        end
    end

    P{5} = { ...
        'Paper3_GSO_Normalized.mat'; ...
        'Paper3_GSO_Laplacian.mat'; ...
        'Paper3_GSO_Adjacency.mat'; ...
        'Paper3_GSO_Modularity.mat'; ...
        'Paper3_GSO_Diffusion_0.mat'; ...
        'Paper3_GSO_Diffusion_05.mat'; ...
        'Paper3_GSO_Diffusion_1.mat'};

    P{6} = { ...
        Reference; ...
        'Paper3_Filter_Layer6A.mat'};

    P{7} = {'Paper3_Layer7.mat'};

    SF = cell(4,1);

    for L = 2:5

        SF{L-1} = sprintf( ...
            'Paper3_Layer%d_StructureFunction.mat',L);
    end
end



function Files = BuildOutputInventory()
% Enumerate the expected statistical output files.

    Files = cell(16,1);

    for L = 1:7

        Files{L} = sprintf( ...
            'Paper3_Layer%d_Statistics.mat',L);
    end

    for L = 2:5

        Files{L+6} = sprintf( ...
            'Paper3_Layer%d_StructureFunction_Statistics.mat',L);
    end

    Files{12} = 'Paper3_ConsolidatedPredictionCurves.mat';

    Files{13} = 'Paper3_PredictionCurveEmbedding_MAD.mat';

    Files{14} = ...
        'Paper3_PredictionCurveEmbedding_Spearman.mat';

    Files{15} = 'Paper3_Integrated_Statistics.mat';

    Files{16} = 'Paper3_Statistics_Manifest.mat';
end



function Archives = LoadArchives(Directory,Files)
% Load computational prediction archives.

    Archives = cell(size(Files));

    for a = 1:numel(Files)

        Archives{a} = load( ...
            fullfile(Directory,Files{a}), ...
            'Results','PredOpts','Cfg');
    end
end



function Inventory = SnapshotFiles(Directory,Files)
% Record file size, modification date and SHA-256
% digest for every specified archive.

    N = numel(Files);

    Filename = string(Files(:));

    NumBytes = zeros(N,1);

    Modified = zeros(N,1);

    Digest = strings(N,1);

    for a = 1:N

        File = fullfile(Directory,Files{a});

        D = dir(File);

        assert(isscalar(D) && ~D.isdir);

        NumBytes(a) = D.bytes;

        Modified(a) = D.datenum;

        Digest(a) = ComputeDigest(File);
    end

    Inventory = table( ...
        Filename,NumBytes,Modified,Digest);
end



function Digest = ComputeDigest(File)
% Compute a SHA-256 digest using bounded-memory
% binary file reads.

    MD = java.security.MessageDigest.getInstance( ...
        'SHA-256');

    FID = fopen(File,'rb');

    assert(FID >= 0);

    Cleanup = onCleanup(@() fclose(FID));

    while true

        Bytes = fread(FID,1024*1024,'*uint8');

        if isempty(Bytes)

            break;
        end

        MD.update(typecast(Bytes(:),'int8'));
    end

    Bytes = typecast(MD.digest(),'uint8');

    Digest = string(lower(reshape( ...
        dec2hex(Bytes,2).',1,[])));

    clear Cleanup;
end



function Splits = ExchangeOuterSplits(Splits)
% Exchange two distinct outer partitions having
% identical training and test sample sizes.
%
% All split-indexed cell fields are exchanged
% together to preserve their internal association.

    M = numel(Splits.tt);

    Pair = [];

    for a = 1:M-1

        for b = a+1:M

            TrainA = PartitionSize(Splits.tt{a});

            TrainB = PartitionSize(Splits.tt{b});

            TestA = PartitionSize(Splits.leftout{a});

            TestB = PartitionSize(Splits.leftout{b});

            if TrainA == TrainB && TestA == TestB && ...
                    ~isequaln(Splits.leftout{a}, ...
                    Splits.leftout{b})

                Pair = [a,b];

                break;
            end
        end

        if ~isempty(Pair)

            break;
        end
    end

    assert(~isempty(Pair), ...
        'No suitable equal-sized outer split pair.');

    Fields = fieldnames(Splits);

    for f = 1:numel(Fields)

        Name = Fields{f};

        Value = Splits.(Name);

        if iscell(Value) && numel(Value) == M

            Value(Pair) = Value(fliplr(Pair));

            Splits.(Name) = Value;
        end
    end
end



function Splits = ExchangeInnerFolds(Splits)
% Exchange two distinct equal-sized inner folds
% while preserving outer partition membership
% and the pairing of inner training and test sets.



    %% 1. Verify partition representation

    assert(all(isfield(Splits, ...
        {'tt','leftout','train','test'})));

    M = numel(Splits.tt);

    assert(numel(Splits.train) == M);

    assert(numel(Splits.test) == M);



    %% 2. Identify and exchange compatible folds

    for m = 1:M

        Train = Splits.train{m};

        Test = Splits.test{m};

        J = numel(Train);

        assert(numel(Test) == J);

        for a = 1:J-1

            for b = a+1:J

                SameTrainSize = ...
                    PartitionSize(Train{a}) == ...
                    PartitionSize(Train{b});

                SameTestSize = ...
                    PartitionSize(Test{a}) == ...
                    PartitionSize(Test{b});

                Distinct = ...
                    ~isequaln(Test{a},Test{b});

                if SameTrainSize && ...
                        SameTestSize && Distinct

                    Train([a,b]) = Train([b,a]);

                    Test([a,b]) = Test([b,a]);

                    Splits.train{m} = Train;

                    Splits.test{m} = Test;

                    fprintf(['Exchanged inner folds ', ...
                        '%d and %d in outer split %d.\n'], ...
                        a,b,m);

                    return;
                end
            end
        end
    end

    error('No suitable equal-sized inner fold pair.');
end



function N = PartitionSize(Value)
% Determine partition size for logical masks or
% numeric participant indices.

    if islogical(Value)

        N = nnz(Value);

    else

        N = numel(Value);
    end
end



function ExpectFailure(Fun)
% Require rejection of an intentionally invalid
% execution.

    Rejected = false;

    try

        Fun();

    catch ME

        Rejected = true;

        fprintf('Expected rejection: %s\n',ME.message);
    end

    assert(Rejected,'Invalid execution was accepted.');
end



function AssertNoOutputs(Directory)
% Ensure that a rejected execution produced no
% statistical MAT archives.

    if isfolder(Directory)

        Files = dir(fullfile(Directory,'*.mat'));

        assert(isempty(Files));
    end
end



function RestoreArchive(File,Backup)
% Restore a temporary computational archive after
% an intentional validation perturbation.

    if isfile(Backup)

        if isfile(File)

            delete(File);
        end

        [Success,Message] = movefile(Backup,File);

        assert(Success,'%s',Message);
    end
end



function CleanupWorkspace(Directory,Keep)
% Remove the isolated validation workspace unless
% explicitly retained for debugging.

    if Keep

        fprintf('Validation workspace retained: %s\n', ...
            Directory);

    elseif isfolder(Directory)

        rmdir(Directory,'s');
    end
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