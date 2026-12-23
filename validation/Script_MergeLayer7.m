clear;
clc;

cd('/Users/bolton/Desktop/Paper3_Reproducibility');

%% 1. File locations

ResultsDir = fullfile(pwd,'Results');

OriginalFile = fullfile(ResultsDir, ...
    'Paper3_Layer7.mat');

JointFile = fullfile(ResultsDir, ...
    'Paper3_Layer7_JointOnly.mat');

BackupFile = fullfile(ResultsDir, ...
    'Paper3_Layer7_PreCorrection.mat');

TemporaryFile = fullfile(ResultsDir, ...
    'Paper3_Layer7_MergeTemporary.mat');

assert(isfile(OriginalFile));
assert(isfile(JointFile));

assert(~isfile(BackupFile), ...
    'Backup already exists. Aborting to prevent overwrite.');

assert(~isfile(TemporaryFile), ...
    'Temporary merge archive already exists.');

%% 2. Load both production archives

O = load(OriginalFile);
J = load(JointFile);

Original = O.Results;
Joint = J.Results;

%% 3. Compatibility checks

MetadataFields = { ...
    'Layer', ...
    'Description', ...
    'KValues', ...
    'FactorNames', ...
    'SubjectIndices', ...
    'FeatureLabels', ...
    'FeatureDimension', ...
    'FeatureIsJoint', ...
    'FeatureIsCosine', ...
    'DirectionLabels', ...
    'JointDirectionIndex', ...
    'CrossFrequencyDefinition', ...
    'EnergyDefinition', ...
    'LogSDIDefinition'};

for i = 1:numel(MetadataFields)

    Field = MetadataFields{i};

    assert(isequaln(Original.(Field),Joint.(Field)), ...
        'Metadata mismatch: %s',Field);
end

% Verify identical prediction settings and partitions.
assert(isequaln(O.PredOpts,J.PredOpts), ...
    'Prediction settings differ between archives.');

% Verify identical analysis configuration.
assert(isequaln(O.Cfg,J.Cfg), ...
    'Analysis configurations differ between archives.');

assert(all(Original.Completed));
assert(all(Joint.Completed));

JointMask = logical(Original.FeatureIsJoint);

DirectionalMask = ~JointMask;

assert(isequal(find(JointMask(:))',8:13));

Nonterminal = Original.KValues < max(Original.KValues);

Fields = {'R2','R2_Cova','LambdaOpt'};

fprintf('Archive compatibility checks passed.\n');

%% 4. Validate the selective archive

for i = 1:numel(Fields)

    Field = Fields{i};

    V = Joint.(Field);

    assert(isequal(size(V),size(Original.(Field))));

    assert(all(isnan( ...
        V(:,:,:,:,:,DirectionalMask)),'all'));

    assert(all(isnan( ...
        V(:,:,:,:,2,JointMask)),'all'));

    assert(all(isnan( ...
        V(~Nonterminal,:,:,:,:,JointMask)),'all'));

    assert(all(isfinite( ...
        V(Nonterminal,:,:,:,1,JointMask)),'all'));

    assert(nnz(isfinite(V)) == 508800);
end

assert(all(Joint.LambdaOpt( ...
    Nonterminal,:,:,:,1,JointMask) > 0,'all'));

assert(isfield(Joint,'JointSpectralDefinition'));

fprintf('Selective archive integrity checks passed.\n');

%% 5. Merge prediction results

Results = Original;

for i = 1:numel(Fields)

    Field = Fields{i};

    Results.(Field)(:,:,:,:,:,JointMask) = ...
        Joint.(Field)(:,:,:,:,:,JointMask);
end

% Record the corrected complementary decomposition.
Results.JointSpectralDefinition = ...
    Joint.JointSpectralDefinition;

% Preserve the original runtime metadata and record
% the additional selective recomputation separately.
Results.JointRecomputationRuntime = Joint.Runtime;

Results.JointRecomputationCompleted = Joint.Completed;

Results.JointRecomputationSource = ...
    'Paper3_Layer7_JointOnly.mat';

Results.JointRecomputationDate = ...
    char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));

%% 6. Validate merged result contents

for i = 1:numel(Fields)

    Field = Fields{i};

    V = Results.(Field);

    % Direction-specific results must remain exactly
    % identical to the original production archive.
    assert(isequaln( ...
        V(:,:,:,:,:,DirectionalMask), ...
        Original.(Field)(:,:,:,:,:,DirectionalMask)), ...
        'Direction-specific results changed: %s',Field);

    % Joint results must be exactly identical to the
    % corrected selective recomputation archive.
    assert(isequaln( ...
        V(:,:,:,:,:,JointMask), ...
        Joint.(Field)(:,:,:,:,:,JointMask)), ...
        'Joint results were not merged correctly: %s',Field);

    % Validate the complete finite-value pattern.
    ExpectedFinite = true(size(V));

    ExpectedFinite(:,:,:,:,2,JointMask) = false;

    ExpectedFinite(~Nonterminal,:,:,:,:,JointMask) = false;

    assert(isequal(isfinite(V),ExpectedFinite), ...
        'Unexpected finite-value pattern: %s',Field);

    assert(all(isnan(V(~ExpectedFinite))), ...
        'Unexpected non-NaN excluded results: %s',Field);

    assert(nnz(isfinite(V)) == 1707200);

    fprintf('%s: merge validation passed.\n',Field);
end

assert(all(Results.LambdaOpt( ...
    isfinite(Results.LambdaOpt)) > 0));

%% 7. Preserve prediction and configuration metadata

PredOpts = O.PredOpts;
Cfg = O.Cfg;

%% 8. Save and verify temporary archive

save(TemporaryFile,'Results','PredOpts','Cfg','-v7.3');

Check = load(TemporaryFile);

assert(isequaln(Check.Results,Results));
assert(isequaln(Check.PredOpts,PredOpts));
assert(isequaln(Check.Cfg,Cfg));

fprintf('Temporary archive verified successfully.\n');

%% 9. Back up the original production archive

[Success,Message] = copyfile(OriginalFile,BackupFile);

assert(Success,'Backup failed: %s',Message);

Backup = load(BackupFile);

assert(isequaln(Backup,O), ...
    'Backup verification failed.');

fprintf('Original production archive backed up.\n');

%% 10. Install the corrected production archive

[Success,Message] = movefile( ...
    TemporaryFile,OriginalFile,'f');

assert(Success,'Archive replacement failed: %s',Message);

Check = load(OriginalFile);

assert(isequaln(Check.Results,Results));
assert(isequaln(Check.PredOpts,PredOpts));
assert(isequaln(Check.Cfg,Cfg));

%% 11. Final summary

fprintf('\nLayer 7 merge summary\n');

fprintf('Direction-specific configurations preserved: %d\n', ...
    nnz(DirectionalMask));

fprintf('Joint configurations replaced: %d\n', ...
    nnz(JointMask));

fprintf('Preserved predictions per result field: %d\n', ...
    nnz(isfinite(Results.R2(:,:,:,:,:,DirectionalMask))));

fprintf('Replaced predictions per result field: %d\n', ...
    nnz(isfinite(Results.R2(:,:,:,:,:,JointMask))));

fprintf('Total predictions per result field: %d\n', ...
    nnz(isfinite(Results.R2)));

fprintf('Completed cutoffs: %d/%d\n', ...
    nnz(Results.Completed),numel(Results.Completed));

fprintf('\nCorrected production archive:\n%s\n',OriginalFile);

fprintf('\nOriginal production backup:\n%s\n',BackupFile);

fprintf('\nLayer 7 merge completed successfully.\n');