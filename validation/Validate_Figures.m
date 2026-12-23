%% Validate_Figures
%
% Description
% -----------
%   Perform an end-to-end smoke test of the Paper 3
%   figure-generation pipeline using synthetic
%   computational archives.
%
%   The test generates synthetic computational
%   results, runs the statistical pipeline, and
%   subsequently generates the main figures.
%
%   All outputs are written to a temporary workspace.
%   Empirical inputs and outputs are not modified.
%
% Notes
% -----
%   This is an execution and output inventory test,
%   not a numerical or graphical equivalence test.
%
%   The temporary workspace is retained to allow
%   inspection of the generated figures.
%
%   The representative Layer 6 transfer function
%   example is not included because it requires
%   empirical participant data.
%
% Dependencies
% ------------
%   Generate_StatisticsValidationArchives
%   Script_Statistics
%   Script_Figures



%% 1. Initialization

Root = fileparts(fileparts(mfilename('fullpath')));

addpath(genpath(fullfile(Root,'src')));

addpath(fullfile(Root,'config'));

addpath(fullfile(Root,'validation'));

StartTime = tic;

fprintf('\nPaper 3 figure-generation smoke test\n');

fprintf('====================================\n');



%% 2. Temporary workspace

Workspace = tempname;

mkdir(Workspace);

InputDir = fullfile(Workspace,'Computational');

StatisticsDir = fullfile(Workspace,'Statistics');

FigureDir = fullfile(Workspace,'Figures');

mkdir(StatisticsDir);

mkdir(FigureDir);

fprintf('\nTemporary workspace:\n%s\n',Workspace);



%% 3. Generate synthetic computational archives

fprintf('\n1. Generate synthetic archives\n');

StepTime = tic;

GeneratedFiles = ...
    Generate_StatisticsValidationArchives(InputDir);

assert(numel(GeneratedFiles)==53, ...
    'Expected 53 computational archives.');

fprintf('Generated archives: %d\n', ...
    numel(GeneratedFiles));

fprintf('Elapsed time: %.4f seconds\n', ...
    toc(StepTime));



%% 4. Run the statistical pipeline

fprintf('\n2. Run statistical pipeline\n');

StepTime = tic;

ExecutionOpts = struct();

ExecutionOpts.Root = Root;

ExecutionOpts.DataDirLoad = InputDir;

ExecutionOpts.DataDirSave = StatisticsDir;

ExecutionOpts.ValidationMode = true;

RunStatistics(ExecutionOpts);

StatFiles = dir(fullfile(StatisticsDir,'*.mat'));

assert(numel(StatFiles)==16, ...
    'Expected 16 statistical output archives.');

fprintf('Statistical archives: %d\n', ...
    numel(StatFiles));

fprintf('Elapsed time: %.4f seconds\n', ...
    toc(StepTime));



%% 5. Run the figure-generation pipeline

fprintf('\n3. Run figure-generation pipeline\n');

StepTime = tic;

FigureOpts = struct();

FigureOpts.DataDirLoad = InputDir;

FigureOpts.StatisticsDir = StatisticsDir;

FigureOpts.FigureDir = FigureDir;

RunFigures(Root,FigureOpts);

fprintf('Elapsed time: %.4f seconds\n', ...
    toc(StepTime));



%% 6. Verify the output inventory


%% 6.1. Expected layer-specific figures

ExpectedFiles = { ...
    'Figure1_CorticalScales.pdf'; ...
    'Figure1_FullAtlasEffect.pdf'};

PanelNames = { ...
    'Structure', ...
    'Function', ...
    'Hungarian', ...
    'Prediction', ...
    'PredictionDifferences'};

for L = 2:5

    for p = 1:numel(PanelNames)

        ExpectedFiles{end+1,1} = sprintf( ...
            'Figure%d_%s.pdf',L,PanelNames{p});
    end
end

ExpectedFiles = [ExpectedFiles; { ...
    'Figure6_Prediction.pdf'; ...
    'Figure6_PredictionDifferences.pdf'; ...
    'Figure7_Prediction.pdf'; ...
    'Figure7_PredictionDifferences.pdf'; ...
    'Figure7_JointFeatures.pdf'}];


%% 6.2. Expected cross-layer figures

ExpectedFiles = [ExpectedFiles; { ...
    'CrossLayer_MDS_MAD_Low.pdf'; ...
    'CrossLayer_MDS_MAD_High.pdf'; ...
    'CrossLayer_MDS_Spearman_Low.pdf'; ...
    'CrossLayer_MDS_Spearman_High.pdf'; ...
    'CrossLayer_IntegratedForest.pdf'; ...
    'CrossLayer_ExtendedBehaviorForest.pdf'}];

assert(numel(ExpectedFiles)==33, ...
    'Incorrect expected figure inventory.');


%% 6.3. Check generated files

fprintf('\n4. Verify figure outputs\n');

Files = dir(fullfile(FigureDir,'*.pdf'));

ActualFiles = {Files.name}';

MissingFiles = setdiff(ExpectedFiles,ActualFiles);

UnexpectedFiles = setdiff(ActualFiles,ExpectedFiles);

if ~isempty(MissingFiles)

    fprintf('\nMissing figures:\n');

    disp(MissingFiles);
end

if ~isempty(UnexpectedFiles)

    fprintf('\nUnexpected figures:\n');

    disp(UnexpectedFiles);
end

assert(isempty(MissingFiles), ...
    'Some expected figures were not generated.');

assert(isempty(UnexpectedFiles), ...
    'Unexpected figures were generated.');

assert(numel(Files)==33, ...
    'Expected exactly 33 PDF files.');

assert(all([Files.bytes]>0), ...
    'At least one generated PDF is empty.');


%% 6.4. Display output inventory

for i = 1:numel(ExpectedFiles)

    idx = find(strcmp( ...
        ActualFiles,ExpectedFiles{i}),1);

    fprintf('%2d/%2d | %8.2f KB | %s\n', ...
        i,numel(ExpectedFiles), ...
        Files(idx).bytes/1024, ...
        ExpectedFiles{i});
end



%% 7. Validation summary

fprintf('\nGlobal smoke test summary\n');

fprintf('=========================\n');

fprintf('Synthetic computational archives: %d/53\n', ...
    numel(GeneratedFiles));

fprintf('Statistical archives: %d/16\n', ...
    numel(StatFiles));

fprintf('Expected figures generated: %d/33\n', ...
    numel(Files));

fprintf('Nonempty PDF files: %d/33\n', ...
    sum([Files.bytes]>0));

fprintf('Missing figures: %d\n', ...
    numel(MissingFiles));

fprintf('Unexpected figures: %d\n', ...
    numel(UnexpectedFiles));

fprintf('Total elapsed time: %.4f seconds\n', ...
    toc(StartTime));

fprintf('\nFIGURE SMOKE TEST PASSED\n');

fprintf('\nTemporary outputs retained in:\n%s\n', ...
    Workspace);

fprintf('\nGenerated figures available in:\n%s\n', ...
    FigureDir);



%% 8. Local execution helpers


function RunStatistics(ExecutionOpts)

    Root = ExecutionOpts.Root;

    run(fullfile(Root,'scripts', ...
        'Script_Statistics.m'));

end


function RunFigures(Root,FigureOpts)

    run(fullfile(Root,'scripts', ...
        'Script_Figures.m'));

end