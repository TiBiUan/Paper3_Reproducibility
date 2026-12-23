%% Script_CompareLayer7
%
% Paper 3 - Layer 7 empirical reproducibility assessment.
%
% Historical comparison of all 13 functional feature
% configurations.
%
% Additional checks:
%   - Participant identities and ordering
%   - Feature metadata
%   - Expected NaN patterns
%   - Regularization parameter discrepancies
%   - Cross-layer FC reference consistency
%   - Full-band prediction equivalence
%   - Full-band variance versus energy comparison

clear;
clc;


%% 1. Paths

Root = '/Users/bolton/Desktop/GSP_Paper3/Results/FinalResults';

HistoricalFile = fullfile(Root,'Layer7_Features.mat');

ResultsDir = '/Users/bolton/Desktop/Paper3_Reproducibility/Results';

assert(isfile(HistoricalFile));
assert(isfolder(ResultsDir));


%% 2. Historical results

Old = load(HistoricalFile,'FinalResults');

H = Old.FinalResults;

clear Old;

KValues = [5:2:215,216];

FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};

SessionNames = {'REST1','REST2'};

DirectionLabels = {'low','high'};

FeatureLabels = { ...
    'FC', ...
    'Cov_off', ...
    'Cov_full', ...
    'Variance_Pearson', ...
    'Variance_Cosine', ...
    'Energy_Pearson', ...
    'Energy_Cosine', ...
    'LogSDI_Pearson', ...
    'LogSDI_Cosine', ...
    'CrossRegional_Pearson', ...
    'CrossRegional_Cosine', ...
    'CrossOff', ...
    'CrossFull'};

FeatureDimension = [ ...
    23220,23220,23436, ...
    216,216,216,216, ...
    216,216,216,216, ...
    46440,46656];

FeatureIsJoint = logical([ ...
    0,0,0,0,0,0,0, ...
    1,1,1,1,1,1]);

FeatureIsCosine = logical([ ...
    0,0,0,0,1,0,1, ...
    0,1,0,1,0,0]);

JointDirectionIndex = 1;

PredictionDimensions = [107,100,4,2,2,13];

NumFeatures = numel(FeatureLabels);


%% 3. Locate reproduced results

Candidates = dir(fullfile(ResultsDir,'*Layer7.mat'));

MatchingFiles = {};

for c = 1:numel(Candidates)

    CurrentFile = fullfile( ...
        Candidates(c).folder,Candidates(c).name);

    Variables = whos('-file',CurrentFile);

    if ~any(strcmp({Variables.name},'Results'))

        continue;
    end

    Tmp = load(CurrentFile,'Results');

    RequiredFields = { ...
        'R2','LambdaOpt','FeatureLabels'};

    if all(isfield(Tmp.Results,RequiredFields))

        if isequal( ...
                size(Tmp.Results.R2), ...
                PredictionDimensions)

            MatchingFiles{end+1} = CurrentFile;
        end
    end

    clear Tmp;
end

assert(numel(MatchingFiles)==1, ...
    ['Expected exactly one compatible Layer 7 archive. ' ...
     'Inspect MatchingFiles if needed.']);

NewFile = MatchingFiles{1};

fprintf('Historical archive: %s\n',HistoricalFile);

fprintf('Reproduced archive: %s\n',NewFile);

N = load(NewFile,'Results','PredOpts','Cfg');

B = N.Results;


%% 4. Metadata and completion checks

assert(numel(H.SubjectIndices)==875);

assert(numel(unique(H.SubjectIndices))==875);

assert(isequal( ...
    double(H.SubjectIndices(:)), ...
    double(B.SubjectIndices(:))), ...
    'Participant identities or ordering differ.');

assert(isequal(H.KValues(:),KValues(:)));

assert(isequal(B.KValues(:),KValues(:)));

assert(isequal(H.FactorNames(:),FactorNames(:)));

assert(isequal(B.FactorNames(:),FactorNames(:)));

assert(isequal(H.FeatureLabels(:),FeatureLabels(:)));

assert(isequal(B.FeatureLabels(:),FeatureLabels(:)));

assert(isequal( ...
    double(H.FeatureDimension(:)), ...
    FeatureDimension(:)));

assert(isequal( ...
    double(B.FeatureDimension(:)), ...
    FeatureDimension(:)));

assert(isequal( ...
    logical(H.FeatureIsJoint(:)), ...
    FeatureIsJoint(:)));

assert(isequal( ...
    logical(B.FeatureIsJoint(:)), ...
    FeatureIsJoint(:)));

assert(isequal( ...
    logical(H.FeatureIsCosine(:)), ...
    FeatureIsCosine(:)));

assert(isequal( ...
    logical(B.FeatureIsCosine(:)), ...
    FeatureIsCosine(:)));

assert(isequal( ...
    H.DirectionLabels(:),DirectionLabels(:)));

assert(isequal( ...
    B.DirectionLabels(:),DirectionLabels(:)));

assert(H.JointDirectionIndex==JointDirectionIndex);

assert(B.JointDirectionIndex==JointDirectionIndex);

assert(numel(H.Completed)==107);

assert(numel(B.Completed)==107);

assert(all(H.Completed(:)));

assert(all(B.Completed(:)));

assert(all(isfinite(B.Runtime(:))));

assert(all(B.Runtime(:)>=0));

fprintf('\nMetadata and completion checks: PASSED\n');

fprintf('Participants: %d\n',numel(H.SubjectIndices));

fprintf('Spectral cutoffs: %d\n',numel(KValues));

fprintf('Feature configurations: %d\n',NumFeatures);


%% 5. Expected finite and NaN patterns

ExpectedFinite = true(PredictionDimensions);

for f = find(FeatureIsJoint)

    % Joint features are stored in direction 1 only.
    ExpectedFinite(:,:,:,:,2,f) = false;

    % Joint features are undefined at K = R.
    ExpectedFinite(end,:,:,:,:,f) = false;
end

PredictionFields = {'R2','LambdaOpt'};

for m = 1:numel(PredictionFields)

    Field = PredictionFields{m};

    A = H.(Field);

    C = B.(Field);

    assert(isequal(size(A),PredictionDimensions));

    assert(isequal(size(C),PredictionDimensions));

    assert(~any(isinf(A(:))));

    assert(~any(isinf(C(:))));

    assert(isequal(isfinite(A),ExpectedFinite), ...
        'Unexpected historical finite-value pattern.');

    assert(isequal(isfinite(C),ExpectedFinite), ...
        'Unexpected reproduced finite-value pattern.');

    assert(isequal(isnan(A),~ExpectedFinite));

    assert(isequal(isnan(C),~ExpectedFinite));

    fprintf('\n%s:\n',Field);

    fprintf('  Finite entries: %d\n', ...
        nnz(ExpectedFinite));

    fprintf('  Expected NaNs: %d\n', ...
        nnz(~ExpectedFinite));
end

assert(nnz(ExpectedFinite)==1707200);

assert(nnz(~ExpectedFinite)==518400);

assert(all(H.LambdaOpt(ExpectedFinite)>0));

assert(all(B.LambdaOpt(ExpectedFinite)>0));

HasAdjusted = isfield(B,'R2_Cova');

if HasAdjusted

    assert(isequal( ...
        size(B.R2_Cova),PredictionDimensions));

    assert(isequal( ...
        isfinite(B.R2_Cova),ExpectedFinite));

    assert(isequal( ...
        isnan(B.R2_Cova),~ExpectedFinite));
end

fprintf('\nFinite-value and NaN checks: PASSED\n');


%% 6. Historical versus reproduced results

LambdaGrid = double(N.PredOpts.Lambda(:));

TotalMismatches = 0;

TotalAdjacent = 0;

for f = 1:NumFeatures

    fprintf('\n========================================\n');
    fprintf('Configuration: %s\n',FeatureLabels{f});
    fprintf('========================================\n');

    fprintf('Feature dimension: %d\n', ...
        FeatureDimension(f));

    fprintf('Joint feature: %d\n', ...
        FeatureIsJoint(f));

    fprintf('Cosine kernel: %d\n', ...
        FeatureIsCosine(f));

    Valid = ExpectedFinite(:,:,:,:,:,f);

    OldR2 = double(H.R2(:,:,:,:,:,f));

    NewR2 = double(B.R2(:,:,:,:,:,f));

    OldLambda = double(H.LambdaOpt(:,:,:,:,:,f));

    NewLambda = double(B.LambdaOpt(:,:,:,:,:,f));

    SameLambda = Valid & ...
        (OldLambda==NewLambda);

    DifferentLambda = Valid & ...
        (OldLambda~=NewLambda);


    %% 6.1. Scientific outputs

    CompareArrays('R2', ...
        OldR2(Valid),NewR2(Valid));

    CompareArrays('LambdaOpt', ...
        OldLambda(Valid),NewLambda(Valid));

    CompareArrays('R2 with identical lambda', ...
        OldR2(SameLambda),NewR2(SameLambda));


    %% 6.2. Lambda mismatch diagnostics

    Idx = find(DifferentLambda);

    NumAdjacent = 0;

    fprintf('\nDiffering lambda selections: %d\n', ...
        numel(Idx));

    for j = 1:numel(Idx)

        CurrentIdx = Idx(j);

        [k,o,t,s,d] = ind2sub( ...
            size(OldLambda),CurrentIdx);

        [ErrorA,GridA] = min(abs( ...
            log(LambdaGrid)-log(OldLambda(CurrentIdx))));

        [ErrorB,GridB] = min(abs( ...
            log(LambdaGrid)-log(NewLambda(CurrentIdx))));

        IsAdjacent = ErrorA<=1e-10 && ...
            ErrorB<=1e-10 && abs(GridA-GridB)==1;

        NumAdjacent = NumAdjacent+IsAdjacent;

        fprintf('\nMismatch %d/%d\n',j,numel(Idx));

        fprintf('  K: %d\n',KValues(k));

        fprintf('  Outer split: %d\n',o);

        fprintf('  Factor: %s\n',FactorNames{t});

        fprintf('  Session: %s\n',SessionNames{s});

        if FeatureIsJoint(f)

            fprintf('  Direction: Joint\n');

        else

            fprintf('  Direction: %s\n', ...
                DirectionLabels{d});
        end

        fprintf('  Lambda A: %.16g\n', ...
            OldLambda(CurrentIdx));

        fprintf('  Lambda B: %.16g\n', ...
            NewLambda(CurrentIdx));

        fprintf('  Grid indices: %d vs %d\n', ...
            GridA,GridB);

        fprintf('  Grid index difference: %d\n', ...
            abs(GridA-GridB));

        fprintf('  R2 A: %.16g\n', ...
            OldR2(CurrentIdx));

        fprintf('  R2 B: %.16g\n', ...
            NewR2(CurrentIdx));

        fprintf('  Absolute R2 difference: %.16g\n', ...
            abs(OldR2(CurrentIdx)-NewR2(CurrentIdx)));
    end

    fprintf('\nAdjacent grid selections: %d/%d\n', ...
        NumAdjacent,numel(Idx));

    TotalMismatches = TotalMismatches+numel(Idx);

    TotalAdjacent = TotalAdjacent+NumAdjacent;


    %% 6.3. Largest prediction discrepancy

    D = abs(OldR2-NewR2);

    D(~Valid) = -Inf;

    [MaxDifference,CurrentIdx] = max(D(:));

    [k,o,t,s,d] = ind2sub(size(D),CurrentIdx);

    fprintf('\nLargest R2 discrepancy:\n');

    fprintf('  K: %d\n',KValues(k));

    fprintf('  Outer split: %d\n',o);

    fprintf('  Factor: %s\n',FactorNames{t});

    fprintf('  Session: %s\n',SessionNames{s});

    if FeatureIsJoint(f)

        fprintf('  Direction: Joint\n');

    else

        fprintf('  Direction: %s\n', ...
            DirectionLabels{d});
    end

    fprintf('  Historical R2: %.16g\n', ...
        OldR2(CurrentIdx));

    fprintf('  Reproduced R2: %.16g\n', ...
        NewR2(CurrentIdx));

    fprintf('  Absolute difference: %.16g\n', ...
        MaxDifference);

    fprintf('  Identical lambda: %d\n', ...
        SameLambda(CurrentIdx));

end


%% 7. Global historical comparison

fprintf('\n========================================\n');
fprintf('GLOBAL HISTORICAL COMPARISON SUMMARY\n');
fprintf('========================================\n');

CompareArrays('Global R2', ...
    H.R2(ExpectedFinite), ...
    B.R2(ExpectedFinite));

CompareArrays('Global LambdaOpt', ...
    H.LambdaOpt(ExpectedFinite), ...
    B.LambdaOpt(ExpectedFinite));

SameLambda = ExpectedFinite & ...
    (H.LambdaOpt==B.LambdaOpt);

CompareArrays('Global R2 with identical lambda', ...
    H.R2(SameLambda), ...
    B.R2(SameLambda));

fprintf('\nTotal differing lambda selections: %d\n', ...
    TotalMismatches);

fprintf('Total adjacent grid selections: %d/%d\n', ...
    TotalAdjacent,TotalMismatches);


%% 8. Cross-layer FC reference comparison

fprintf('\n========================================\n');
fprintf('CROSS-LAYER FC REFERENCE COMPARISON\n');
fprintf('Layer 2 NFD vs Layer 7 FC\n');
fprintf('========================================\n');

ReferenceFile = fullfile(ResultsDir, ...
    'Paper3_Property_NormalizedFiberDensity.mat');

FCIndex = find(strcmp(FeatureLabels,'FC'));

assert(isscalar(FCIndex));

if isfile(ReferenceFile)

    Ref = load(ReferenceFile,'Results','PredOpts');

    A = Ref.Results;

    assert(isequal(A.KValues(:),B.KValues(:)));

    assert(isequal(A.FactorNames(:),B.FactorNames(:)));

    assert(isequal( ...
        double(A.SubjectIndices(:)), ...
        double(B.SubjectIndices(:))));

    assert(all(A.Completed(:)));

    assert(isequaln(Ref.PredOpts,N.PredOpts), ...
        'Prediction settings differ from Layer 2.');

    fprintf('Reference metadata checks: PASSED\n');

    CompareArrays('FC R2 vs Layer 2', ...
        A.R2,B.R2(:,:,:,:,:,FCIndex));

    CompareArrays('FC LambdaOpt vs Layer 2', ...
        A.LambdaOpt,B.LambdaOpt(:,:,:,:,:,FCIndex));

    if HasAdjusted && isfield(A,'R2_Cova')

        CompareArrays('FC R2_Cova vs Layer 2', ...
            A.R2_Cova,B.R2_Cova(:,:,:,:,:,FCIndex));
    end

    SameLambda = A.LambdaOpt == ...
        B.LambdaOpt(:,:,:,:,:,FCIndex);

    CurrentR2 = B.R2(:,:,:,:,:,FCIndex);

    CompareArrays( ...
        'FC R2 vs Layer 2 with identical lambda', ...
        A.R2(SameLambda),CurrentR2(SameLambda));

else

    fprintf('Layer 2 reference archive not found.\n');

    fprintf('Cross-layer comparison skipped.\n');
end


%% 9. Full-band prediction equivalence

fprintf('\n========================================\n');
fprintf('FULL-BAND PREDICTION EQUIVALENCE\n');
fprintf('========================================\n');

assert(KValues(end)==216);

for f = find(~FeatureIsJoint)

    fprintf('\nConfiguration: %s\n',FeatureLabels{f});

    CompareArrays('Historical full-band low vs high R2', ...
        H.R2(end,:,:,:,1,f), ...
        H.R2(end,:,:,:,2,f));

    CompareArrays('Reproduced full-band low vs high R2', ...
        B.R2(end,:,:,:,1,f), ...
        B.R2(end,:,:,:,2,f));

    CompareArrays( ...
        'Historical full-band low vs high LambdaOpt', ...
        H.LambdaOpt(end,:,:,:,1,f), ...
        H.LambdaOpt(end,:,:,:,2,f));

    CompareArrays( ...
        'Reproduced full-band low vs high LambdaOpt', ...
        B.LambdaOpt(end,:,:,:,1,f), ...
        B.LambdaOpt(end,:,:,:,2,f));

    if HasAdjusted

        CompareArrays( ...
            'Reproduced full-band low vs high R2_Cova', ...
            B.R2_Cova(end,:,:,:,1,f), ...
            B.R2_Cova(end,:,:,:,2,f));
    end
end


%% 10. Exploratory variance versus energy comparison

% Variance and energy are not necessarily identical.
%
% Energy includes the contribution of the temporal
% mean, whereas variance is computed after centering.
%
% The following comparison is descriptive and is
% not a required equivalence test.

fprintf('\n========================================\n');
fprintf('FULL-BAND VARIANCE VS ENERGY\n');
fprintf('========================================\n');

Pairs = [4,6;5,7];

for p = 1:size(Pairs,1)

    f1 = Pairs(p,1);

    f2 = Pairs(p,2);

    fprintf('\n%s vs %s\n', ...
        FeatureLabels{f1},FeatureLabels{f2});

    CompareArrays('Historical full-band R2', ...
        H.R2(end,:,:,:,:,f1), ...
        H.R2(end,:,:,:,:,f2));

    CompareArrays('Reproduced full-band R2', ...
        B.R2(end,:,:,:,:,f1), ...
        B.R2(end,:,:,:,:,f2));

    CompareArrays('Historical full-band LambdaOpt', ...
        H.LambdaOpt(end,:,:,:,:,f1), ...
        H.LambdaOpt(end,:,:,:,:,f2));

    CompareArrays('Reproduced full-band LambdaOpt', ...
        B.LambdaOpt(end,:,:,:,:,f1), ...
        B.LambdaOpt(end,:,:,:,:,f2));

end


%% 11. Completion

fprintf('\n========================================\n');
fprintf('Layer 7 comparison completed successfully.\n');
fprintf('========================================\n');


%% Local functions

function CompareArrays(Label,A,B)

    assert(numel(A)==numel(B), ...
        'Array dimensions differ.');

    A = double(A(:));

    B = double(B(:));

    assert(all(isfinite(A)));

    assert(all(isfinite(B)));

    D = abs(A-B);

    Num = numel(D);

    fprintf('\n%s comparison:\n',Label);

    fprintf('  Number of comparisons: %d\n',Num);

    if Num==0

        return;
    end

    NumExact = nnz(D==0);

    fprintf('  Exact matches: %d/%d (%.9f%%)\n', ...
        NumExact,Num,100*NumExact/Num);

    fprintf('  Maximum absolute difference: %.16g\n', ...
        max(D));

    fprintf('  Mean absolute difference: %.16g\n', ...
        mean(D));

    fprintf('  RMSE: %.16g\n', ...
        sqrt(mean(D.^2)));

end