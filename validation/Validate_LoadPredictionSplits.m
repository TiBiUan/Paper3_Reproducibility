% Validate_LoadPredictionSplits
%
% Description:
%   Validates the loading and integrity verification of the
%   archived behavioral prediction partitions used in Paper 3.
%
%   Participant identifiers and family relationships are
%   independently recovered from the original input files.
%   The loaded prediction partitions and metadata are then
%   compared against the archived structures.
%
%   Additional tests assess the rejection of incompatible
%   datasets, prediction configurations and deliberately
%   corrupted partition archives.
%
% Notes:
%   - Functional and structural imaging data are not loaded.
%   - All 100 outer splits and 300 inner folds are verified.
%   - Corrupted archives are written to a temporary directory.
%   - The original input files are never modified.
%   - The temporary directory is removed after validation,
%     including when a validation test fails.
%
% Dependencies:
%   GSPTB_Paper3Config
%   GSPTB_IsSameFamily
%   GSPTB_LoadPredictionSplits



%% 1. Initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

Timer = tic;

Cfg = GSPTB_Paper3Config();

TestsPassed = 0;

NumTests = 10;

NumRejectionTests = 0;

% Load the archived prediction partitions directly.
Original = load(fullfile(Root,'Paper3_PredictionSplits.mat'), ...
    'PredSplits','SplitInfo');

% Independently recover participant identifiers.
Subjects = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data = struct();

Data.SubjectIndices = Subjects.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

% Independently reconstruct the family kernel using the
% same convention as the Paper 3 data loader.
if Cfg.Data.UseFamilyStructure

    Family = load(fullfile(Root,'Parents.mat'),'Parents');

    Parents = Family.Parents(Cfg.Data.ToLoad,:);

    Data.FamilyKernel = GSPTB_IsSameFamily(Parents);

else

    Data.FamilyKernel = eye(Data.NumSubjects);
end

% Create an isolated directory for corruption tests.
TempRoot = tempname;

mkdir(TempRoot);

Cleanup = onCleanup(@() rmdir(TempRoot,'s'));

TempFile = fullfile(TempRoot,'Paper3_PredictionSplits.mat');



%% 2. Test 1: Independent dataset compatibility

[PredSplits,SplitInfo] = ...
    GSPTB_LoadPredictionSplits(Cfg,Data,Root);

% Both archived structures must be returned unchanged.
assert(isequal(PredSplits,Original.PredSplits), ...
    'Loaded prediction partitions differ from the archive.');

assert(isequal(SplitInfo,Original.SplitInfo), ...
    'Loaded partition metadata differ from the archive.');

% Verify independently recovered participant information.
assert(isequal(SplitInfo.SubjectIndices(:), ...
    Data.SubjectIndices(:)), ...
    'Participant identifiers differ from the archive.');

assert(isequal(SplitInfo.FamilyKernel,Data.FamilyKernel), ...
    'Reconstructed family kernel differs from the archive.');

TestsPassed = TestsPassed+1;

fprintf('Test 1: Independent dataset compatibility -- PASS\n');



%% 3. Test 2: Random number generator preservation

RngBefore = rng;

GSPTB_LoadPredictionSplits(Cfg,Data,Root);

RngAfter = rng;

assert(isequal(RngBefore,RngAfter), ...
    'The loader modified the random number generator state.');

TestsPassed = TestsPassed+1;

fprintf('Test 2: Random number generator preservation -- PASS\n');



%% 4. Test 3: Participant incompatibility

% Change participant ordering while preserving cohort size.
BadData = Data;

Order = [2,1,3:Data.NumSubjects];

BadData.SubjectIndices = Data.SubjectIndices(Order);

BadData.FamilyKernel = Data.FamilyKernel(Order,Order);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,Root), ...
    'participant mismatch');

NumRejectionTests = NumRejectionTests+1;

% Change one participant identifier.
BadData = Data;

BadData.SubjectIndices(1) = max(Data.SubjectIndices)+1;

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,Root), ...
    'participant mismatch');

NumRejectionTests = NumRejectionTests+1;

% Restrict the dataset to a smaller participant subset.
BadData = Data;

Keep = 1:Data.NumSubjects-1;

BadData.SubjectIndices = Data.SubjectIndices(Keep);

BadData.NumSubjects = numel(Keep);

BadData.FamilyKernel = Data.FamilyKernel(Keep,Keep);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,Root), ...
    'participant mismatch');

NumRejectionTests = NumRejectionTests+1;

% Supply an inconsistent participant count.
BadData = Data;

BadData.NumSubjects = Data.NumSubjects-1;

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,Root), ...
    'participant count mismatch');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 3: Participant incompatibility -- PASS\n');



%% 5. Test 4: Family kernel incompatibility

BadData = Data;

% Toggle one off-diagonal family relationship.
BadData.FamilyKernel(1,2) = ...
    double(Data.FamilyKernel(1,2) == 0);

BadData.FamilyKernel(2,1) = ...
    BadData.FamilyKernel(1,2);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,Root), ...
    'family kernel mismatch');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 4: Family kernel incompatibility -- PASS\n');



%% 6. Test 5: Prediction configuration incompatibility

% Incorrect number of outer splits.
BadCfg = Cfg;

BadCfg.Prediction.NumOuterSplits = ...
    Cfg.Prediction.NumOuterSplits+1;

MustFail(@() GSPTB_LoadPredictionSplits(BadCfg,Data,Root), ...
    'number of outer splits mismatch');

NumRejectionTests = NumRejectionTests+1;

% Incorrect number of inner folds.
BadCfg = Cfg;

BadCfg.Prediction.NumInnerFolds = ...
    Cfg.Prediction.NumInnerFolds+1;

MustFail(@() GSPTB_LoadPredictionSplits(BadCfg,Data,Root), ...
    'number of inner folds mismatch');

NumRejectionTests = NumRejectionTests+1;

% Incorrect left-out fraction.
BadCfg = Cfg;

BadCfg.Prediction.LeftOutFraction = ...
    Cfg.Prediction.LeftOutFraction+0.01;

MustFail(@() GSPTB_LoadPredictionSplits(BadCfg,Data,Root), ...
    'left-out fraction mismatch');

NumRejectionTests = NumRejectionTests+1;

% Incorrect random seed.
BadCfg = Cfg;

BadCfg.Prediction.RandomSeed = ...
    Cfg.Prediction.RandomSeed+1;

MustFail(@() GSPTB_LoadPredictionSplits(BadCfg,Data,Root), ...
    'random seed mismatch');

NumRejectionTests = NumRejectionTests+1;

% Incorrect archived random generator.
Bad = Original;

Bad.SplitInfo.RandomGenerator = 'combRecursive';

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'random generator mismatch');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 5: Prediction configuration incompatibility -- PASS\n');



%% 7. Test 6: Missing files, variables and fields

% Missing archive file.
delete(TempFile);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'partition file not found');

NumRejectionTests = NumRejectionTests+1;

% Missing metadata variable.
Bad = rmfield(Original,'SplitInfo');

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Missing prediction partitions or metadata');

NumRejectionTests = NumRejectionTests+1;

% Missing prediction partition variable.
Bad = rmfield(Original,'PredSplits');

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Missing prediction partitions or metadata');

NumRejectionTests = NumRejectionTests+1;

% Missing partition structure field.
Bad = Original;

Bad.PredSplits = rmfield(Bad.PredSplits,'train');

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Missing required prediction partition fields');

NumRejectionTests = NumRejectionTests+1;

% Missing metadata structure field.
Bad = Original;

Bad.SplitInfo = rmfield(Bad.SplitInfo,'FamilyKernel');

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Missing required prediction partition metadata');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 6: Missing files, variables and fields -- PASS\n');



%% 8. Test 7: Invalid indices and partition dimensions

% Invalid participant indices.
InvalidValues = {0,-1,1.5,NaN,Inf,Data.NumSubjects+1};

for i = 1:numel(InvalidValues)

    Bad = Original;

    Bad.PredSplits.tt{1}(1) = InvalidValues{i};

    WriteArchive(TempFile,Bad);

    MustFail(@() ...
        GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot),'');
end

NumRejectionTests = NumRejectionTests+numel(InvalidValues);

% Duplicate participant indices.
Bad = Original;

Bad.PredSplits.tt{1}(1) = Bad.PredSplits.tt{1}(2);

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Duplicate participant indices');

NumRejectionTests = NumRejectionTests+1;

% Empty participant partition.
Bad = Original;

Bad.PredSplits.tt{1} = [];

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot),'');

NumRejectionTests = NumRejectionTests+1;

% Incorrect number of outer partitions.
Bad = Original;

Bad.PredSplits.tt(end) = [];

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Invalid outer partition structure');

NumRejectionTests = NumRejectionTests+1;

% Incorrect number of inner training folds.
Bad = Original;

Bad.PredSplits.train{1}(end) = [];

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Invalid inner training structure');

NumRejectionTests = NumRejectionTests+1;

% Incorrect number of inner validation folds.
Bad = Original;

Bad.PredSplits.test{1}(end) = [];

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Invalid inner validation structure');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 7: Invalid indices and dimensions -- PASS\n');



%% 9. Test 8: Outer partition integrity

% Introduce overlap between outer training and test sets.
Bad = Original;

Bad.PredSplits.tt{1}(end+1) = ...
    Bad.PredSplits.leftout{1}(1);

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Participant overlap in outer split');

NumRejectionTests = NumRejectionTests+1;

% Remove a participant from the outer training set.
Bad = Original;

Bad.PredSplits.tt{1}(end) = [];

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Incomplete participant coverage');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 8: Outer partition integrity -- PASS\n');



%% 10. Test 9: Inner partition integrity

% Introduce overlap between inner training and validation.
Bad = Original;

Bad.PredSplits.train{1}{1}(end+1) = ...
    Bad.PredSplits.test{1}{1}(1);

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Participant overlap in outer split 1, inner fold 1');

NumRejectionTests = NumRejectionTests+1;

% Remove a participant from an inner training set.
Bad = Original;

Bad.PredSplits.train{1}{1}(end) = [];

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Invalid participant coverage');

NumRejectionTests = NumRejectionTests+1;

% Introduce an outer test participant into an inner fold.
Bad = Original;

Bad.PredSplits.train{1}{1}(1) = ...
    Bad.PredSplits.leftout{1}(1);

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Invalid participant coverage');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 9: Inner partition integrity -- PASS\n');



%% 11. Test 10: Family separation and validation coverage


%% 11.1. Outer family leakage

% Introduce a family relationship across an otherwise
% valid outer partition. Modify both the supplied family
% kernel and archived metadata to bypass the preliminary
% metadata compatibility check.
Bad = Original;

BadData = Data;

i = Bad.PredSplits.tt{1}(1);

j = Bad.PredSplits.leftout{1}(1);

BadData.FamilyKernel(i,j) = 1;

BadData.FamilyKernel(j,i) = 1;

Bad.SplitInfo.FamilyKernel = BadData.FamilyKernel;

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,TempRoot), ...
    'Family leakage in outer split 1.');

NumRejectionTests = NumRejectionTests+1;


%% 11.2. Inner family leakage

% Introduce a family relationship across an inner fold,
% while keeping both participants in the outer training
% set of the first outer split.
Bad = Original;

BadData = Data;

i = Bad.PredSplits.train{1}{1}(1);

j = Bad.PredSplits.test{1}{1}(1);

BadData.FamilyKernel(i,j) = 1;

BadData.FamilyKernel(j,i) = 1;

Bad.SplitInfo.FamilyKernel = BadData.FamilyKernel;

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,BadData,TempRoot), ...
    'Family leakage in outer split 1, inner fold 1');

NumRejectionTests = NumRejectionTests+1;


%% 11.3. Incomplete inner validation coverage

% Duplicate one complete inner fold. Each individual
% fold remains valid, but participants no longer appear
% exactly once across the inner validation sets.
Bad = Original;

Bad.PredSplits.train{1}{2} = Bad.PredSplits.train{1}{1};

Bad.PredSplits.test{1}{2} = Bad.PredSplits.test{1}{1};

WriteArchive(TempFile,Bad);

MustFail(@() GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot), ...
    'Invalid inner validation coverage');

NumRejectionTests = NumRejectionTests+1;

TestsPassed = TestsPassed+1;

fprintf('Test 10: Family separation and coverage -- PASS\n');



%% 12. Recovery after corruption tests

% Restore an unmodified copy of the original archive.
WriteArchive(TempFile,Original);

[RecoveredSplits,RecoveredInfo] = ...
    GSPTB_LoadPredictionSplits(Cfg,Data,TempRoot);

assert(isequal(RecoveredSplits,Original.PredSplits), ...
    'Prediction partitions differ after archive recovery.');

assert(isequal(RecoveredInfo,Original.SplitInfo), ...
    'Partition metadata differ after archive recovery.');

% Confirm that the original input archive remains unchanged.
OriginalAfter = load( ...
    fullfile(Root,'Paper3_PredictionSplits.mat'), ...
    'PredSplits','SplitInfo');

assert(isequal(OriginalAfter,Original), ...
    'The original prediction partition archive was modified.');



%% 13. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Participants: %d\n',Data.NumSubjects);

fprintf('Exact participant identifier match: %d\n', ...
    isequal(SplitInfo.SubjectIndices(:),Data.SubjectIndices(:)));

fprintf('Exact family kernel match: %d\n', ...
    isequal(SplitInfo.FamilyKernel,Data.FamilyKernel));

fprintf('Exact prediction partition match: %d\n', ...
    isequal(PredSplits,Original.PredSplits));

fprintf('Exact partition metadata match: %d\n', ...
    isequal(SplitInfo,Original.SplitInfo));

fprintf('Outer splits verified: %d\n', ...
    SplitInfo.NumOuterSplits);

fprintf('Inner folds verified: %d\n', ...
    SplitInfo.NumOuterSplits*SplitInfo.NumInnerFolds);

fprintf('Random number generator preserved: %d\n', ...
    isequal(RngBefore,RngAfter));

fprintf('Invalid configurations rejected: %d\n', ...
    NumRejectionTests);

fprintf('Archive recovery successful: %d\n', ...
    isequal(RecoveredSplits,Original.PredSplits) && ...
    isequal(RecoveredInfo,Original.SplitInfo));

fprintf('Original archive unchanged: %d\n', ...
    isequal(OriginalAfter,Original));

% Remove the temporary validation directory.
clear Cleanup;

assert(~isfolder(TempRoot), ...
    'Temporary validation directory was not removed.');

fprintf('Temporary directory removed: %d\n', ...
    ~isfolder(TempRoot));

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



function WriteArchive(File,Archive)
% WriteArchive - Write a temporary prediction partition archive.
%
% Inputs:
%   File    - Destination MAT file.
%   Archive - Structure containing the variables to be saved.
%
% Notes:
%   Structure fields are saved as individual MAT file
%   variables, allowing missing-variable tests.

    save(File,'-struct','Archive');
end



function MustFail(Fun,ExpectedMessage)
% MustFail - Verify that a function call raises an error.
%
% Inputs:
%   Fun             - Function handle without input arguments.
%
%   ExpectedMessage - Expected substring of the error message.
%                     An empty string accepts any error.
%
% Notes:
%   Message matching is case insensitive.

    Failed = false;

    try

        Fun();

    catch ME

        Failed = true;

        if ~isempty(ExpectedMessage)

            assert(contains(ME.message,ExpectedMessage, ...
                'IgnoreCase',true), ...
                ['Unexpected error message.\nExpected: %s\n' ...
                 'Observed: %s'],ExpectedMessage,ME.message);
        end
    end

    assert(Failed,'An invalid configuration was accepted.');
end