%% Script_CompareLayer6
%
% Paper 3 - Layer 6 empirical reproducibility assessment.
%
% Compares historical and reproduced results for:
%
%   1. Heat kernel, index matching
%   2. Heat kernel, power matching
%   3. Regularized filter, index matching
%   4. Regularized filter, power matching
%
% Scientific outputs:
%   R2
%   R2_Cova
%   LambdaOpt
%   EffectiveK
%   RetainedPower
%
% Additional checks:
%   Effective bandwidth calibration
%   Retained power calibration
%   Full-band convergence
%   Cross-layer reference consistency

clear;
clc;


%% 1. Paths

Root = '/Users/bolton/Desktop/GSP_Paper3/Results/FinalResults';

HistoricalFile = fullfile(Root,'Layer6_Filters.mat');

ResultsDir = '/Users/bolton/Desktop/Paper3_Reproducibility/Results';

assert(isfile(HistoricalFile));
assert(isfolder(ResultsDir));


%% 2. Historical results

Old = load(HistoricalFile,'FinalResults');

H = Old.FinalResults.Layer6A;

clear Old;

KValues = [5:2:215,216];

FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};

SessionNames = {'REST1','REST2'};

FilterNames = {'Low','High'};

FilterLabels = { ...
    'Heat_Indices', ...
    'Heat_Power', ...
    'Regularized_Indices', ...
    'Regularized_Power'};

FilterMethods = { ...
    'heat','heat','regularized','regularized'};

FilterCriteria = { ...
    'indices','power','indices','power'};

PredictionDimensions = [107,100,4,2,2,4];

CalibrationDimensions = [107,2,2,4];


%% 3. Locate reproduced results

% Identify the result archive from its scientific fields.
% This avoids relying on an assumed output filename.

Candidates = dir(fullfile(ResultsDir,'*Filter*.mat'));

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
        'R2','R2_Cova','LambdaOpt', ...
        'EffectiveK','RetainedPower','FilterLabels'};

    if all(isfield(Tmp.Results,RequiredFields))

        if isequal( ...
                size(Tmp.Results.R2), ...
                PredictionDimensions)

            MatchingFiles{end+1} = CurrentFile;
        end
    end

    clear Tmp;
end

assert(numel(MatchingFiles) == 1, ...
    ['Expected exactly one compatible Layer 6 archive. ' ...
     'Inspect MatchingFiles and select manually if needed.']);

NewFile = MatchingFiles{1};

fprintf('Historical archive: %s\n',HistoricalFile);

fprintf('Reproduced archive: %s\n',NewFile);

N = load(NewFile,'Results','PredOpts','Cfg');

B = N.Results;


%% 4. Metadata and completion checks

assert(numel(H.SubjectIndices) == 875);

assert(numel(unique(H.SubjectIndices)) == 875);

assert(isequal( ...
    double(H.SubjectIndices(:)), ...
    double(B.SubjectIndices(:))), ...
    'Participant identities or ordering differ.');

assert(isequal(H.KValues(:),KValues(:)));

assert(isequal(B.KValues(:),KValues(:)));

assert(isequal(H.FactorNames(:),FactorNames(:)));

assert(isequal(B.FactorNames(:),FactorNames(:)));

assert(isequal(H.FilterLabels(:),FilterLabels(:)));

assert(isequal(B.FilterLabels(:),FilterLabels(:)));

assert(isequal(H.FilterMethods(:),FilterMethods(:)));

assert(isequal(B.FilterMethods(:),FilterMethods(:)));

assert(isequal(H.FilterCriteria(:),FilterCriteria(:)));

assert(isequal(B.FilterCriteria(:),FilterCriteria(:)));

assert(numel(H.Completed) == 107);

assert(numel(B.Completed) == 107);

assert(all(H.Completed(:)));

assert(all(B.Completed(:)));

PredictionFields = {'R2','R2_Cova','LambdaOpt'};

CalibrationFields = {'EffectiveK','RetainedPower'};

for m = 1:numel(PredictionFields)

    Field = PredictionFields{m};

    assert(isequal( ...
        size(H.(Field)),PredictionDimensions));

    assert(isequal( ...
        size(B.(Field)),PredictionDimensions));

    assert(all(isfinite(H.(Field)(:))));

    assert(all(isfinite(B.(Field)(:))));
end

for m = 1:numel(CalibrationFields)

    Field = CalibrationFields{m};

    assert(isequal( ...
        size(H.(Field)),CalibrationDimensions));

    assert(isequal( ...
        size(B.(Field)),CalibrationDimensions));

    assert(all(isfinite(H.(Field)(:))));

    assert(all(isfinite(B.(Field)(:))));
end

assert(all(H.LambdaOpt(:)>0));

assert(all(B.LambdaOpt(:)>0));

assert(all(isfinite(B.Runtime(:))));

assert(all(B.Runtime(:)>=0));

fprintf('\nMetadata and completion checks: PASSED\n');

fprintf('Participants: %d\n',numel(H.SubjectIndices));

fprintf('Spectral cutoffs: %d\n',numel(KValues));

fprintf('Filter configurations: %d\n',numel(FilterLabels));


%% 5. Historical vs reproduced results

LambdaGrid = double(N.PredOpts.Lambda(:));

for f = 1:numel(FilterLabels)

    fprintf('\n========================================\n');
    fprintf('Configuration: %s\n',FilterLabels{f});
    fprintf('========================================\n');

    OldLambda = double(H.LambdaOpt(:,:,:,:,:,f));

    NewLambda = double(B.LambdaOpt(:,:,:,:,:,f));

    SameLambda = OldLambda == NewLambda;


    %% 5.1. Prediction results

    CompareArrays('R2', ...
        H.R2(:,:,:,:,:,f), ...
        B.R2(:,:,:,:,:,f));

    CompareArrays('R2_Cova', ...
        H.R2_Cova(:,:,:,:,:,f), ...
        B.R2_Cova(:,:,:,:,:,f));

    CompareArrays('LambdaOpt',OldLambda,NewLambda);


    %% 5.2. Prediction agreement conditional on lambda

    OldR2 = H.R2(:,:,:,:,:,f);

    NewR2 = B.R2(:,:,:,:,:,f);

    OldR2Cova = H.R2_Cova(:,:,:,:,:,f);

    NewR2Cova = B.R2_Cova(:,:,:,:,:,f);

    CompareArrays('R2 with identical lambda', ...
        OldR2(SameLambda),NewR2(SameLambda));

    CompareArrays('R2_Cova with identical lambda', ...
        OldR2Cova(SameLambda), ...
        NewR2Cova(SameLambda));


    %% 5.3. Lambda mismatch diagnostics

    Idx = find(~SameLambda);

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

        IsAdjacent = ErrorA <= 1e-10 && ...
            ErrorB <= 1e-10 && abs(GridA-GridB)==1;

        NumAdjacent = NumAdjacent+IsAdjacent;

        fprintf('\nMismatch %d/%d\n',j,numel(Idx));

        fprintf('  K: %d\n',KValues(k));

        fprintf('  Outer split: %d\n',o);

        fprintf('  Factor: %s\n',FactorNames{t});

        fprintf('  Session: %s\n',SessionNames{s});

        fprintf('  Filter: %s\n',FilterNames{d});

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

        fprintf('  R2_Cova A: %.16g\n', ...
            OldR2Cova(CurrentIdx));

        fprintf('  R2_Cova B: %.16g\n', ...
            NewR2Cova(CurrentIdx));

        fprintf('  Absolute R2_Cova difference: %.16g\n', ...
            abs(OldR2Cova(CurrentIdx)- ...
                NewR2Cova(CurrentIdx)));
    end

    fprintf('\nAdjacent grid selections: %d/%d\n', ...
        NumAdjacent,numel(Idx));


    %% 5.4. Largest prediction discrepancies

    PrintLargestPredictionDifference( ...
        'R2',OldR2,NewR2,SameLambda, ...
        KValues,FactorNames,SessionNames,FilterNames);

    PrintLargestPredictionDifference( ...
        'R2_Cova',OldR2Cova,NewR2Cova,SameLambda, ...
        KValues,FactorNames,SessionNames,FilterNames);


    %% 5.5. Filter calibration summaries

    CompareArrays('EffectiveK', ...
        H.EffectiveK(:,:,:,f), ...
        B.EffectiveK(:,:,:,f));

    CompareArrays('RetainedPower', ...
        H.RetainedPower(:,:,:,f), ...
        B.RetainedPower(:,:,:,f));

end


%% 6. Global historical comparison

fprintf('\n========================================\n');
fprintf('GLOBAL HISTORICAL COMPARISON SUMMARY\n');
fprintf('========================================\n');

for m = 1:numel(PredictionFields)

    Field = PredictionFields{m};

    CompareArrays(Field,H.(Field),B.(Field));
end

for m = 1:numel(CalibrationFields)

    Field = CalibrationFields{m};

    CompareArrays(Field,H.(Field),B.(Field));
end

SameLambda = H.LambdaOpt == B.LambdaOpt;

CompareArrays('Global R2 with identical lambda', ...
    H.R2(SameLambda),B.R2(SameLambda));

CompareArrays('Global R2_Cova with identical lambda', ...
    H.R2_Cova(SameLambda),B.R2_Cova(SameLambda));


%% 7. Effective bandwidth calibration

fprintf('\n========================================\n');
fprintf('EFFECTIVE BANDWIDTH CALIBRATION\n');
fprintf('========================================\n');

TargetK = repmat(KValues(:),[1,2,2]);

IndexMatchedFilters = [1,3];

for f = IndexMatchedFilters

    fprintf('\nConfiguration: %s\n',FilterLabels{f});

    CompareArrays('Historical EffectiveK vs target K', ...
        H.EffectiveK(:,:,:,f),TargetK);

    CompareArrays('Reproduced EffectiveK vs target K', ...
        B.EffectiveK(:,:,:,f),TargetK);
end


%% 8. Retained power calibration

fprintf('\n========================================\n');
fprintf('RETAINED POWER CALIBRATION\n');
fprintf('========================================\n');

% Both power-matched filters target the retained
% power of the same rectangular reference filter.
%
% Their participant-averaged retained power should
% therefore agree to numerical precision.

CompareArrays( ...
    'Historical Heat_Power vs Regularized_Power', ...
    H.RetainedPower(:,:,:,2), ...
    H.RetainedPower(:,:,:,4));

CompareArrays( ...
    'Reproduced Heat_Power vs Regularized_Power', ...
    B.RetainedPower(:,:,:,2), ...
    B.RetainedPower(:,:,:,4));


%% 9. Calibration range checks

fprintf('\n========================================\n');
fprintf('CALIBRATION RANGE CHECKS\n');
fprintf('========================================\n');

R = 216;

Tolerance = 1e-8;

assert(all(B.EffectiveK(:)>=-Tolerance));

assert(all(B.EffectiveK(:)<=R+Tolerance));

assert(all(B.RetainedPower(:)>=-Tolerance));

assert(all(B.RetainedPower(:)<=1+Tolerance));

fprintf('EffectiveK range: [%.16g, %.16g]\n', ...
    min(B.EffectiveK(:)),max(B.EffectiveK(:)));

fprintf('RetainedPower range: [%.16g, %.16g]\n', ...
    min(B.RetainedPower(:)),max(B.RetainedPower(:)));

fprintf('Calibration range checks: PASSED\n');


%% 10. Full-band calibration

fprintf('\n========================================\n');
fprintf('FULL-BAND CALIBRATION: K = R\n');
fprintf('========================================\n');

assert(KValues(end)==R);

FullK = B.EffectiveK(end,:,:,:);

FullPower = B.RetainedPower(end,:,:,:);

CompareArrays('Full-band EffectiveK vs R', ...
    FullK,R*ones(size(FullK)));

CompareArrays('Full-band RetainedPower vs 1', ...
    FullPower,ones(size(FullPower)));


%% 11. Full-band prediction equivalence

fprintf('\n========================================\n');
fprintf('FULL-BAND PREDICTION EQUIVALENCE\n');
fprintf('========================================\n');

% At K = R, every filter should retain the entire
% signal. All filters and both directions should
% therefore reproduce conventional FC prediction.

for f = 1:numel(FilterLabels)

    fprintf('\nConfiguration: %s\n',FilterLabels{f});

    CompareArrays('Full-band low vs high R2', ...
        B.R2(end,:,:,:,1,f), ...
        B.R2(end,:,:,:,2,f));

    CompareArrays('Full-band low vs high R2_Cova', ...
        B.R2_Cova(end,:,:,:,1,f), ...
        B.R2_Cova(end,:,:,:,2,f));

    CompareArrays('Full-band low vs high LambdaOpt', ...
        B.LambdaOpt(end,:,:,:,1,f), ...
        B.LambdaOpt(end,:,:,:,2,f));

    if f > 1

        CompareArrays('Full-band R2 vs Heat_Indices', ...
            B.R2(end,:,:,:,:,1), ...
            B.R2(end,:,:,:,:,f));

        CompareArrays('Full-band R2_Cova vs Heat_Indices', ...
            B.R2_Cova(end,:,:,:,:,1), ...
            B.R2_Cova(end,:,:,:,:,f));

        CompareArrays('Full-band LambdaOpt vs Heat_Indices', ...
            B.LambdaOpt(end,:,:,:,:,1), ...
            B.LambdaOpt(end,:,:,:,:,f));
    end
end


%% 12. Cross-layer reference comparison

fprintf('\n========================================\n');
fprintf('CROSS-LAYER FULL-BAND REFERENCE\n');
fprintf('Layer 2 NFD vs Layer 6 smooth filters\n');
fprintf('========================================\n');

ReferenceFile = fullfile(ResultsDir, ...
    'Paper3_Property_NormalizedFiberDensity.mat');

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

    for f = 1:numel(FilterLabels)

        fprintf('\nConfiguration: %s\n',FilterLabels{f});

        CompareArrays('Full-band R2 vs Layer 2', ...
            A.R2(end,:,:,:,:), ...
            B.R2(end,:,:,:,:,f));

        CompareArrays('Full-band R2_Cova vs Layer 2', ...
            A.R2_Cova(end,:,:,:,:), ...
            B.R2_Cova(end,:,:,:,:,f));

        CompareArrays('Full-band LambdaOpt vs Layer 2', ...
            A.LambdaOpt(end,:,:,:,:), ...
            B.LambdaOpt(end,:,:,:,:,f));
    end

else

    fprintf('Layer 2 reference file not found.\n');

    fprintf('Cross-layer comparison skipped.\n');
end


%% 13. Completion

fprintf('\n========================================\n');
fprintf('Layer 6 comparison completed successfully.\n');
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

    if Num == 0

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


function PrintLargestPredictionDifference( ...
    Label,A,B,SameLambda,KValues, ...
    FactorNames,SessionNames,FilterNames)

    D = abs(double(A)-double(B));

    [MaxDifference,Idx] = max(D(:));

    [k,o,t,s,d] = ind2sub(size(D),Idx);

    fprintf('\nLargest %s discrepancy:\n',Label);

    fprintf('  K: %d\n',KValues(k));

    fprintf('  Outer split: %d\n',o);

    fprintf('  Factor: %s\n',FactorNames{t});

    fprintf('  Session: %s\n',SessionNames{s});

    fprintf('  Filter: %s\n',FilterNames{d});

    fprintf('  Historical value: %.16g\n',A(Idx));

    fprintf('  Reproduced value: %.16g\n',B(Idx));

    fprintf('  Absolute difference: %.16g\n', ...
        MaxDifference);

    fprintf('  Identical lambda: %d\n', ...
        SameLambda(Idx));

end