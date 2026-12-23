%% Validate_GSPTB_LoadPaper3Data
%
% Validate participant selection, familial information, behavioral
% scores, framewise displacement, functional time courses and
% correspondence with atlas-specific anatomical geometry.
%
% Synthetic validation is complemented by empirical validation
% using the original Paper 3 input data.

clear;
clc;



%% 0. Configuration

% Path to the original Paper 3 Inputs directory.
Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

% Enable empirical validation.
RunEmpirical = true;

% Initialize validation.
NumPassed = 0;
NumTests = 8 + 2*RunEmpirical;
Timer = tic;

fprintf('GSPTB_LoadPaper3Data validation\n');
fprintf('================================\n\n');



%% Prepare synthetic input data

% Create a temporary input directory.
SyntheticRoot = tempname;
mkdir(SyntheticRoot);
mkdir(fullfile(SyntheticRoot,'Scale3'));

Cleanup = onCleanup(@() rmdir(SyntheticRoot,'s'));

% Use the actual Scale 3 geometry.
copyfile(fullfile(Root,'Scale3','Geometry.mat'), ...
    fullfile(SyntheticRoot,'Scale3','Geometry.mat'));

% Synthetic dataset dimensions.
N = 6;
T = 8;
R = 274;

% Participant identifiers.
Subject_Indices = [101,205,307,412,523,634];

save(fullfile(SyntheticRoot,'Subject_Indices.mat'), ...
    'Subject_Indices');

% Familial relationships.
% Participants 1 and 2 share both parents.
% Participants 3 and 4 share one parent.
Parents = [
    11,21
    11,21
    12,22
    12,23
    13,24
    14,25
    ];

save(fullfile(SyntheticRoot,'Parents.mat'),'Parents');

% Behavioral scores.
Factor_Scores = reshape(1:N*4,N,4)/10;

save(fullfile(SyntheticRoot,'Factor_Scores.mat'), ...
    'Factor_Scores');

% Framewise displacement.
FramewiseDisplacement = ...
    reshape(1:T*N*4,T,N,4)/1000;

save(fullfile(SyntheticRoot,'FramewiseDisplacement.mat'), ...
    'FramewiseDisplacement');

% Functional time courses.
% Values uniquely identify sessions, participants, runs,
% time points and regions.
X_REST1 = cell(1,N);
X_REST2 = cell(1,N);

for s = 1:N

    X_REST1{s} = cell(1,2);
    X_REST2{s} = cell(1,2);

    for r = 1:2

        Base = reshape(1:T*R,T,R);

        X_REST1{s}{r} = ...
            single(Base + 10000*s + 100000*r);

        X_REST2{s}{r} = ...
            double(Base + 10000*s + 100000*r + 1000000);
    end
end

save(fullfile(SyntheticRoot,'Scale3','X_REST1.mat'), ...
    'X_REST1');

save(fullfile(SyntheticRoot,'Scale3','X_REST2.mat'), ...
    'X_REST2');

% Retain independent reference data.
Reference.SubjectIndices = Subject_Indices;
Reference.Parents = Parents;
Reference.FactorScores = Factor_Scores;
Reference.FramewiseDisplacement = FramewiseDisplacement;
Reference.X_REST1 = X_REST1;
Reference.X_REST2 = X_REST2;

% Define the synthetic configuration.
BaseCfg = GSPTB_Paper3Config();
BaseCfg.Data.ToLoad = 1:N;
BaseCfg.Tasks.NumTimePoints = [T,T];

fprintf('Synthetic dataset prepared\n');
fprintf('Participants: %d\n',N);
fprintf('Regions: %d\n',R);
fprintf('Time points per run: %d\n\n',T);



%% 1. Default cortical-only loading

fprintf('Test 1: Default cortical-only loading\n');

Cfg = BaseCfg;

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,SyntheticRoot);
Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

ExpectedRegions = [1:108,136:243];

assert(Data.NumSubjects == N);
assert(Data.NumRegions == 216);

assert(isequal(Data.RegionIndices(:), ...
    ExpectedRegions(:)));

assert(isequal(Data.RegionIndices(:), ...
    Geometry.RegionIndices(:)));

CheckData(Data,Reference,Cfg,1:N,ExpectedRegions);

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 2. Full-parcellation loading

fprintf('Test 2: Full-parcellation loading\n');

Cfg = BaseCfg;
Cfg.Atlas.IsCortexOnly = false;

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,SyntheticRoot);
Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

assert(Data.NumRegions == R);
assert(Geometry.NumRegions == R);

CheckData(Data,Reference,Cfg,1:N,1:R);

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 3. Non-monotonic participant and regional selection

fprintf('Test 3: Participant and regional ordering\n');

ExpectedSubjects = [6,2,4,1];
ExpectedRegions = [274,136,109,1,243];

Cfg = BaseCfg;
Cfg.Data.ToLoad = ExpectedSubjects;
Cfg.Atlas.IsCortexOnly = false;
Cfg.Atlas.RegionIndices = ExpectedRegions;

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,SyntheticRoot);
Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

assert(Data.NumSubjects == numel(ExpectedSubjects));
assert(Data.NumRegions == numel(ExpectedRegions));

assert(isequal(Data.RegionIndices(:), ...
    Geometry.RegionIndices(:)));

assert(isequal(Geometry.CorticalIndices,[2;4;5]));

CheckData(Data,Reference,Cfg, ...
    ExpectedSubjects,ExpectedRegions);

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 4. Behavioral targets and familial relationships

fprintf('Test 4: Behavioral targets and familial relationships\n');

Cfg = BaseCfg;

[~,Cfg] = GSPTB_LoadGeometry(Cfg,SyntheticRoot);
Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

% Independently specified expected family kernel.
ExpectedKernel = [
    1,1,0,0,0,0
    1,1,0,0,0,0
    0,0,1,1,0,0
    0,0,1,1,0,0
    0,0,0,0,1,0
    0,0,0,0,0,1
    ];

assert(isequal(double(Data.FamilyKernel), ...
    ExpectedKernel));

assert(isequal(Data.Parents,Parents));

% Verify each behavioral target separately.
for b = 1:numel(Cfg.Behavior.Names)

    Name = Cfg.Behavior.Names{b};

    assert(isequal(Data.FactorScores.(Name), ...
        Factor_Scores(:,b)));

end

% Verify familial relationships after participant reordering.
Idx = [4,1,3,2];

Cfg.Data.ToLoad = Idx;
Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

assert(isequal(double(Data.FamilyKernel), ...
    ExpectedKernel(Idx,Idx)));

assert(isequal(Data.Parents,Parents(Idx,:)));

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 5. Loading without familial information

fprintf('Test 5: Loading without familial information\n');

Cfg = BaseCfg;
Cfg.Data.UseFamilyStructure = false;
Cfg.Data.ToLoad = [5,2,1];

[~,Cfg] = GSPTB_LoadGeometry(Cfg,SyntheticRoot);

% Temporarily remove the familial information file.
ParentsPath = fullfile(SyntheticRoot,'Parents.mat');
BackupPath = fullfile(SyntheticRoot,'Parents_Backup.mat');

movefile(ParentsPath,BackupPath);

Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

% Restore the familial information file.
movefile(BackupPath,ParentsPath);

assert(isempty(Data.Parents));

assert(isequal(Data.FamilyKernel, ...
    eye(numel(Cfg.Data.ToLoad))));

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 6. Preservation of numerical precision

fprintf('Test 6: Preservation of numerical precision\n');

Cfg = BaseCfg;

[~,Cfg] = GSPTB_LoadGeometry(Cfg,SyntheticRoot);
Data = GSPTB_LoadPaper3Data(Cfg,SyntheticRoot);

for s = 1:N

    for r = 1:2

        assert(isa(Data.X_REST1{s}{r},'single'));
        assert(isa(Data.X_REST2{s}{r},'double'));
    end
end

CheckData(Data,Reference,Cfg, ...
    1:N,[1:108,136:243]);

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 7. Invalid configurations

fprintf('Test 7: Invalid configurations\n');

% Geometry has not been initialized.
Cfg = BaseCfg;

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    'GSPTB:UninitializedAtlas','');

fprintf('  Uninitialized atlas -- PASS\n');

% Initialize a valid configuration.
[~,ValidCfg] = GSPTB_LoadGeometry(BaseCfg,SyntheticRoot);

% Duplicate participant indices.
Cfg = ValidCfg;
Cfg.Data.ToLoad = [1,1,2];

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Participant selection indices must be unique.');

fprintf('  Duplicate participant indices -- PASS\n');

% Out-of-range participant indices.
Cfg = ValidCfg;
Cfg.Data.ToLoad = [1,N+1];

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', '');

fprintf('  Out-of-range participant indices -- PASS\n');

% Duplicate regional indices.
Cfg = ValidCfg;
Cfg.Atlas.RegionIndices = [1,1,2];
Cfg.Atlas.NumRegions = 3;

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Region selection indices must be unique.');

fprintf('  Duplicate regional indices -- PASS\n');

% Inconsistent selected-region count.
Cfg = ValidCfg;
Cfg.Atlas.NumRegions = Cfg.Atlas.NumRegions + 1;

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'The number of selected regions is inconsistent');

fprintf('  Inconsistent region count -- PASS\n');

% Invalid behavioral target name.
Cfg = ValidCfg;
Cfg.Behavior.Names{1} = 'Invalid name';

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Behavioral target names must be valid');

fprintf('  Invalid behavioral target name -- PASS\n');

% Duplicate behavioral target names.
Cfg = ValidCfg;
Cfg.Behavior.Names{2} = Cfg.Behavior.Names{1};

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Behavioral target names must be unique');

fprintf('  Duplicate behavioral targets -- PASS\n');

% Inconsistent session configuration.
Cfg = ValidCfg;
Cfg.Tasks.NumRuns = 2;

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'The number of runs must be specified');

fprintf('  Inconsistent session configuration -- PASS\n');

% Unequal acquisition lengths.
Cfg = ValidCfg;
Cfg.Tasks.NumTimePoints = [T,T+1];

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'requires equal acquisition lengths');

fprintf('  Unequal acquisition lengths -- PASS\n');

NumPassed = NumPassed + 1;
fprintf('\n');



%% 8. Invalid input files and dimensions

fprintf('Test 8: Invalid input files and dimensions\n');

Cfg = ValidCfg;

% Missing file.
FilePath = fullfile(SyntheticRoot,'Factor_Scores.mat');
BackupPath = fullfile(SyntheticRoot,'Factor_Scores_Backup.mat');

movefile(FilePath,BackupPath);

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    'GSPTB:MissingFile','');

movefile(BackupPath,FilePath);

fprintf('  Missing file -- PASS\n');

% Missing variable.
UnexpectedVariable = 1;

save(FilePath,'UnexpectedVariable');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    'GSPTB:MissingVariable','');

save(FilePath,'Factor_Scores');

fprintf('  Missing variable -- PASS\n');

% Invalid behavioral score dimensions.
Factor_Scores = Reference.FactorScores(:,1:3);
save(FilePath,'Factor_Scores');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Behavioral score dimensions are inconsistent');

Factor_Scores = Reference.FactorScores;
save(FilePath,'Factor_Scores');

fprintf('  Invalid behavioral dimensions -- PASS\n');

% Invalid FD dimensions.
FilePath = fullfile(SyntheticRoot, ...
    'FramewiseDisplacement.mat');

FramewiseDisplacement = ...
    Reference.FramewiseDisplacement(:,:,1:3);

save(FilePath,'FramewiseDisplacement');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Unexpected framewise displacement dimensions');

FramewiseDisplacement = Reference.FramewiseDisplacement;
save(FilePath,'FramewiseDisplacement');

fprintf('  Invalid FD dimensions -- PASS\n');

% Invalid functional participant count.
FilePath = fullfile(SyntheticRoot,'Scale3','X_REST1.mat');

X_REST1 = Reference.X_REST1(1:end-1);
save(FilePath,'X_REST1');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Unexpected participant organization');

fprintf('  Invalid functional participant count -- PASS\n');

% Invalid functional run count.
X_REST1 = Reference.X_REST1;
X_REST1{1} = X_REST1{1}(1);
save(FilePath,'X_REST1');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', 'Unexpected run count');

fprintf('  Invalid functional run count -- PASS\n');

% Invalid functional regional dimension.
X_REST1 = Reference.X_REST1;
X_REST1{1}{1} = X_REST1{1}{1}(:,1:end-1);
save(FilePath,'X_REST1');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', '');

fprintf('  Invalid functional regional dimension -- PASS\n');

% Invalid functional temporal dimension.
X_REST1 = Reference.X_REST1;
X_REST1{1}{1} = X_REST1{1}{1}(1:end-1,:);
save(FilePath,'X_REST1');

MustFail(@() GSPTB_LoadPaper3Data(Cfg,SyntheticRoot), ...
    '', '');

fprintf('  Invalid functional temporal dimension -- PASS\n');

% Restore valid functional input.
X_REST1 = Reference.X_REST1;
save(FilePath,'X_REST1');

NumPassed = NumPassed + 1;
fprintf('\n');



%% 9. Empirical reference configuration

if RunEmpirical

    fprintf('Test 9: Empirical reference configuration\n');

    TestTimer = tic;

    Cfg = GSPTB_Paper3Config();

    % Select participants in non-monotonic order.
    ExpectedSubjects = [875,1,437];

    Cfg.Data.ToLoad = ExpectedSubjects;

    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    ExpectedRegions = [1:108,136:243];

    assert(Data.NumSubjects == 3);
    assert(Data.NumRegions == 216);

    assert(isequal(Data.RegionIndices(:), ...
        ExpectedRegions(:)));

    assert(isequal(Data.RegionIndices(:), ...
        Geometry.RegionIndices(:)));

    % Verify participant identifiers.
    Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
        'Subject_Indices');

    assert(isequal(Data.SubjectIndices, ...
        Loaded.Subject_Indices(ExpectedSubjects)));

    % Verify familial information.
    Loaded = load(fullfile(Root,'Parents.mat'),'Parents');

    assert(isequaln(Data.Parents, ...
        Loaded.Parents(ExpectedSubjects,:)));

    % Verify family kernel properties.
    assert(isequal(Data.FamilyKernel,Data.FamilyKernel'));
    assert(all(diag(Data.FamilyKernel) == 1));

    % Verify behavioral scores.
    Loaded = load(fullfile(Root,'Factor_Scores.mat'), ...
        'Factor_Scores');

    for b = 1:numel(Cfg.Behavior.Names)

        Name = Cfg.Behavior.Names{b};

        assert(isequaln(Data.FactorScores.(Name), ...
            Loaded.Factor_Scores(ExpectedSubjects,b)));
    end

    % Verify FD.
    Loaded = load(fullfile(Root,'FramewiseDisplacement.mat'), ...
        'FramewiseDisplacement');

    assert(isequaln(Data.FramewiseDisplacement, ...
        Loaded.FramewiseDisplacement(:,ExpectedSubjects,:)));

    clear Loaded

    % Verify functional time courses directly.
    CheckEmpiricalFunctional(Data,Cfg,Root, ...
        ExpectedSubjects,ExpectedRegions);

    NumPassed = NumPassed + 1;

    fprintf('  Elapsed time: %.2f seconds\n',toc(TestTimer));
    fprintf('  PASS\n\n');
end



%% 10. Empirical geometry-functional correspondence

if RunEmpirical

    fprintf('Test 10: Empirical correspondence across scales\n');

    ExpectedFull = [126,172,274,504];

    ExpectedCorticalIndices = {
        [1:34,62:95]
        [1:57,85:141]
        [1:108,136:243]
        [1:223,251:473]
        };

    for Scale = 1:4

        TestTimer = tic;

        Cfg = GSPTB_Paper3Config();

        ExpectedSubjects = [875,1];

        % Deliberately reordered cortical, non-cortical
        % and brainstem regions.
        CorticalIdx = ExpectedCorticalIndices{Scale};

        ExpectedRegions = [
            ExpectedFull(Scale), ...
            CorticalIdx(end), ...
            CorticalIdx(1), ...
            CorticalIdx(1)+numel(CorticalIdx)/2
            ];

        Cfg.Data.ToLoad = ExpectedSubjects;
        Cfg.Atlas.Scale = Scale;
        Cfg.Atlas.IsCortexOnly = false;
        Cfg.Atlas.RegionIndices = ExpectedRegions;

        [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
        Data = GSPTB_LoadPaper3Data(Cfg,Root);

        assert(Data.NumSubjects == 2);
        assert(Data.NumRegions == 4);

        assert(Geometry.NumRegions == 4);
        assert(Cfg.Atlas.NumRegionsFull == ...
            ExpectedFull(Scale));

        assert(isequal(Data.RegionIndices(:), ...
            ExpectedRegions(:)));

        assert(isequal(Data.RegionIndices(:), ...
            Geometry.RegionIndices(:)));

        assert(isequal(Geometry.CorticalIndices,[2;3]));

        CheckEmpiricalFunctional(Data,Cfg,Root, ...
            ExpectedSubjects,ExpectedRegions);

        fprintf('  Scale %d -- PASS (%.2f seconds)\n', ...
            Scale,toc(TestTimer));

        clear Data Geometry
    end

    NumPassed = NumPassed + 1;
    fprintf('\n');
end



%% 11. Global validation summary

fprintf('Global validation summary\n');
fprintf('=========================\n');
fprintf('Tests passed: %d/%d\n',NumPassed,NumTests);
fprintf('Elapsed time: %.2f seconds\n',toc(Timer));

assert(NumPassed == NumTests, ...
    'Not all validation tests passed.');

if RunEmpirical

    fprintf('\nAll synthetic and empirical tests passed.\n');

else

    fprintf('\nAll synthetic tests passed.\n');
    fprintf('Empirical validation was not performed.\n');
end

% Remove synthetic input data.
clear Cleanup



%% Local validation functions

function CheckData(Data,Reference,Cfg,Subjects,Regions)
% Verify exact agreement with independently selected reference data.

    assert(Data.NumSubjects == numel(Subjects));
    assert(Data.NumRegions == numel(Regions));

    assert(isequal(Data.SubjectIndices, ...
        Reference.SubjectIndices(Subjects)));

    assert(isequal(Data.RegionIndices(:),Regions(:)));

    assert(isequaln(Data.FramewiseDisplacement, ...
        Reference.FramewiseDisplacement(:,Subjects,:)));

    for b = 1:numel(Cfg.Behavior.Names)

        Name = Cfg.Behavior.Names{b};

        assert(isequaln(Data.FactorScores.(Name), ...
            Reference.FactorScores(Subjects,b)));
    end

    for t = 1:numel(Cfg.Tasks.Names)

        Name = ['X_',Cfg.Tasks.Names{t}];

        assert(numel(Data.(Name)) == numel(Subjects));

        for s = 1:numel(Subjects)

            assert(numel(Data.(Name){s}) == ...
                Cfg.Tasks.NumRuns(t));

            for r = 1:Cfg.Tasks.NumRuns(t)

                Expected = ...
                    Reference.(Name){Subjects(s)}{r}(:,Regions);

                Actual = Data.(Name){s}{r};

                assert(strcmp(class(Actual),class(Expected)));
                assert(isequaln(Actual,Expected));
            end
        end
    end
end


function CheckEmpiricalFunctional(Data,Cfg,Root,Subjects,Regions)
% Verify selected empirical functional data against original MAT-files.

    ScaleDir = fullfile(Root, ...
        sprintf('Scale%d',Cfg.Atlas.Scale));

    for t = 1:numel(Cfg.Tasks.Names)

        Name = ['X_',Cfg.Tasks.Names{t}];

        Loaded = load(fullfile(ScaleDir,[Name,'.mat']),Name);
        X = Loaded.(Name);

        clear Loaded

        assert(numel(Data.(Name)) == numel(Subjects));

        for s = 1:numel(Subjects)

            assert(numel(Data.(Name){s}) == ...
                Cfg.Tasks.NumRuns(t));

            for r = 1:Cfg.Tasks.NumRuns(t)

                Expected = X{Subjects(s)}{r}(:,Regions);
                Actual = Data.(Name){s}{r};

                assert(strcmp(class(Actual),class(Expected)));

                assert(isequaln(Actual,Expected), ...
                    ['Functional data mismatch for %s, ' ...
                     'participant %d, run %d.'], ...
                    Name,Subjects(s),r);
            end
        end

        clear X
    end
end


function MustFail(FunctionHandle,ExpectedIdentifier,ExpectedMessage)
% Verify that a function call fails as expected.

    Failed = false;

    try

        FunctionHandle();

    catch ME

        Failed = true;

        if ~isempty(ExpectedIdentifier)

            assert(strcmp(ME.identifier,ExpectedIdentifier), ...
                'Expected error "%s", but received "%s".', ...
                ExpectedIdentifier,ME.identifier);
        end

        if ~isempty(ExpectedMessage)

            assert(contains(ME.message,ExpectedMessage), ...
                'Unexpected error message: %s.',ME.message);
        end

        if isempty(ExpectedIdentifier) && isempty(ExpectedMessage)

            assert(startsWith(ME.identifier,'MATLAB:'), ...
                'Unexpected error identifier: %s.',ME.identifier);
        end
    end

    assert(Failed,'Expected function call to fail.');
end