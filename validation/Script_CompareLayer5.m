%% Script_CompareLayer5
%
% Paper 3 - Layer 5 empirical reproducibility assessment.
%
% Compares historical and reproduced behavioral prediction
% results for all seven graph operator configurations.
%
% Additional comparisons:
%   1. Layer 2 NFD vs Layer 5 normalized Laplacian.
%   2. Layer 5 normalized Laplacian vs diffusion alpha = 0.

clear;
clc;


%% 1. Paths

Root = '/Users/bolton/Desktop/GSP_Paper3/Results/FinalResults';

HistoricalFile = fullfile(Root,'Layer5_GSOs.mat');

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

FilterNames = {'Low','High'};

ExpectedDimensions = [107,100,4,2,2];

NumExpected = prod(ExpectedDimensions);

assert(numel(H.SubjectIndices) == 875);
assert(numel(unique(H.SubjectIndices)) == 875);

assert(isequal(H.FactorNames(:),FactorNames(:)));
assert(isequal(H.SessionNames(:),SessionNames(:)));
assert(isequal(H.FilterNames(:),FilterNames(:)));


%% 3. Configuration correspondence

HistoricalFields = { ...
    'UnnormL', ...
    'NormL', ...
    'Adj', ...
    'Mod', ...
    'Diff0', ...
    'Diff05', ...
    'Diff1'};

NewLabels = { ...
    'Laplacian', ...
    'Normalized', ...
    'Adjacency', ...
    'Modularity', ...
    'Diffusion_0', ...
    'Diffusion_05', ...
    'Diffusion_1'};

OperatorNames = { ...
    'laplacian', ...
    'normalized', ...
    'adjacency', ...
    'modularity', ...
    'diffusion', ...
    'diffusion', ...
    'diffusion'};

AlphaLevels = [0,0,0,0,0,0.5,1];

ExpectedOrders = { ...
    'ascend', ...
    'ascend', ...
    'descend', ...
    'descend', ...
    'descend', ...
    'descend', ...
    'descend'};

NumConfigurations = numel(HistoricalFields);

assert(numel(fieldnames(H.Prediction)) == ...
    NumConfigurations);


%% 4. Global accumulators

Global = InitializeSummary();

NewResults = struct();

ReferencePredOpts = [];

ReferenceCfg = [];


%% 5. Historical vs reproduced results

fprintf('\n========================================\n');
fprintf('Layer 5 reproducibility assessment\n');
fprintf('========================================\n');

fprintf('Participants: %d\n',numel(H.SubjectIndices));
fprintf('Configurations: %d\n',NumConfigurations);
fprintf('Comparisons per configuration: %d\n',NumExpected);
fprintf('Total comparisons per metric: %d\n', ...
    NumExpected*NumConfigurations);


for c = 1:NumConfigurations

    OldField = HistoricalFields{c};

    NewLabel = NewLabels{c};

    fprintf('\n========================================\n');
    fprintf('Configuration: %s\n',NewLabel);
    fprintf('Historical field: %s\n',OldField);
    fprintf('========================================\n');


    %% 5.1. Load results

    A = H.Prediction.(OldField);

    NewFile = fullfile(ResultsDir, ...
        sprintf('Paper3_GSO_%s.mat',NewLabel));

    assert(isfile(NewFile), ...
        'Missing result file: %s',NewFile);

    N = load(NewFile,'Results','PredOpts','Cfg');

    B = N.Results;


    %% 5.2. Metadata checks

    assert(isequal(A.KValues(:),KValues(:)));

    assert(isequal(B.KValues(:),KValues(:)));

    assert(isequal(B.FactorNames(:),FactorNames(:)));

    % Historical SubjectIndices contains actual HCP IDs.
    assert(isequal( ...
        double(H.SubjectIndices(:)), ...
        double(B.SubjectIndices(:))), ...
        'Participant identities or ordering differ.');

    assert(B.PropertyIndex == 3);

    assert(strcmp( ...
        B.GraphShiftOperator,OperatorNames{c}));

    assert(strcmp( ...
        B.EigenvalueOrder,ExpectedOrders{c}));

    % Alpha is computationally relevant only for diffusion.
    if strcmp(OperatorNames{c},'diffusion')

        assert(B.Alpha == AlphaLevels(c));
    end


    %% 5.3. Shared prediction settings

    if c == 1

        ReferencePredOpts = N.PredOpts;

        ReferenceCfg = N.Cfg;

    else

        assert(isequaln(N.PredOpts,ReferencePredOpts), ...
            'Prediction settings differ across operators.');

        assert(isequaln(N.Cfg,ReferenceCfg), ...
            'Shared configuration differs across operators.');
    end


    %% 5.4. Completion and dimension checks

    assert(islogical(B.Completed));

    assert(isequal(size(B.Completed),[107,1]));

    assert(all(B.Completed));

    assert(isequal(size(A.R2),ExpectedDimensions));

    assert(isequal(size(B.R2),ExpectedDimensions));

    assert(isequal(size(A.LambdaOpt),ExpectedDimensions));

    assert(isequal(size(B.LambdaOpt),ExpectedDimensions));

    assert(isequal(size(B.R2_Cova),ExpectedDimensions));

    assert(all(isfinite(A.R2(:))));

    assert(all(isfinite(B.R2(:))));

    assert(all(isfinite(A.LambdaOpt(:))));

    assert(all(isfinite(B.LambdaOpt(:))));

    assert(all(isfinite(B.R2_Cova(:))));

    assert(all(A.LambdaOpt(:)>0));

    assert(all(B.LambdaOpt(:)>0));

    assert(all(isfinite(B.Runtime(:))));

    assert(all(B.Runtime(:)>=0));

    fprintf('Metadata and completion checks: PASSED\n');


    %% 5.5. Numerical comparison

    Current = ComparePredictionResults( ...
        A,B,KValues,FactorNames, ...
        SessionNames,FilterNames, ...
        ReferencePredOpts.Lambda);

    Global = AccumulateSummary(Global,Current);


    %% 5.6. Retain results for consistency checks

    NewResults.(NewLabel) = B;

    clear A B N Current;
end


%% 6. Global historical comparison summary

fprintf('\n========================================\n');
fprintf('GLOBAL HISTORICAL COMPARISON SUMMARY\n');
fprintf('========================================\n');

assert(Global.Num == ...
    NumExpected*NumConfigurations);

PrintSummary(Global);


%% 7. Cross-layer normalized Laplacian comparison

fprintf('\n========================================\n');
fprintf('CROSS-LAYER REFERENCE COMPARISON\n');
fprintf('Layer 2 NFD vs Layer 5 normalized Laplacian\n');
fprintf('========================================\n');

Layer2File = fullfile(ResultsDir, ...
    'Paper3_Property_NormalizedFiberDensity.mat');

if isfile(Layer2File)

    L2 = load(Layer2File,'Results','PredOpts','Cfg');

    A = L2.Results;

    B = NewResults.Normalized;

    assert(isequal(A.KValues(:),B.KValues(:)));

    assert(isequal(A.FactorNames(:),B.FactorNames(:)));

    assert(isequal( ...
        double(A.SubjectIndices(:)), ...
        double(B.SubjectIndices(:))));

    assert(A.PropertyIndex == B.PropertyIndex);

    assert(all(A.Completed));

    assert(all(B.Completed));

    assert(isequaln(L2.PredOpts,ReferencePredOpts));

    assert(isequal(size(A.R2),ExpectedDimensions));

    assert(isequal(size(A.LambdaOpt),ExpectedDimensions));

    assert(all(isfinite(A.R2(:))));

    assert(all(isfinite(A.LambdaOpt(:))));

    fprintf('Metadata and completion checks: PASSED\n');

    CrossLayer = ComparePredictionResults( ...
        A,B,KValues,FactorNames, ...
        SessionNames,FilterNames, ...
        ReferencePredOpts.Lambda);

    clear L2 A B;

else

    fprintf('Layer 2 reference file not found.\n');
    fprintf('Cross-layer comparison skipped.\n');
end


%% 8. Normalized Laplacian vs diffusion alpha = 0

fprintf('\n========================================\n');
fprintf('WITHIN-LAYER OPERATOR EQUIVALENCE\n');
fprintf('Normalized Laplacian vs diffusion alpha = 0\n');
fprintf('========================================\n');

A = NewResults.Normalized;

B = NewResults.Diffusion_0;

WithinLayer = ComparePredictionResults( ...
    A,B,KValues,FactorNames, ...
    SessionNames,FilterNames, ...
    ReferencePredOpts.Lambda);


%% 9. Historical operator equivalence

fprintf('\n========================================\n');
fprintf('HISTORICAL OPERATOR EQUIVALENCE\n');
fprintf('Normalized Laplacian vs diffusion alpha = 0\n');
fprintf('========================================\n');

A = H.Prediction.NormL;

B = H.Prediction.Diff0;

HistoricalEquivalence = ComparePredictionResults( ...
    A,B,KValues,FactorNames, ...
    SessionNames,FilterNames, ...
    ReferencePredOpts.Lambda);


%% 10. Completion

fprintf('\n========================================\n');
fprintf('Layer 5 comparison completed successfully.\n');
fprintf('========================================\n');


%% Local functions

function S = InitializeSummary()

    S = struct();

    S.Num = 0;

    S.R2Exact = 0;
    S.R2Max = 0;
    S.R2SumAbs = 0;
    S.R2SumSq = 0;

    S.LambdaExact = 0;
    S.LambdaMax = 0;

    S.NumSameLambda = 0;
    S.SameLambdaMax = 0;
    S.SameLambdaSumAbs = 0;
    S.SameLambdaSumSq = 0;

    S.NumDifferentLambda = 0;
    S.NumAdjacentLambda = 0;

end


function S = ComparePredictionResults( ...
    A,B,KValues,FactorNames, ...
    SessionNames,FilterNames,LambdaGrid)

    S = InitializeSummary();

    assert(isequal(size(A.R2),size(B.R2)));

    assert(isequal(size(A.LambdaOpt),size(B.LambdaOpt)));

    R2A = double(A.R2);
    R2B = double(B.R2);

    LA = double(A.LambdaOpt);
    LB = double(B.LambdaOpt);

    assert(all(isfinite(R2A(:))));
    assert(all(isfinite(R2B(:))));
    assert(all(isfinite(LA(:))));
    assert(all(isfinite(LB(:))));

    DR2 = abs(R2A-R2B);

    DLambda = abs(LA-LB);

    SameLambda = LA == LB;

    DifferentLambda = ~SameLambda;


    % Global R2 agreement.

    S.Num = numel(DR2);

    S.R2Exact = nnz(DR2 == 0);

    S.R2Max = max(DR2(:));

    S.R2SumAbs = sum(DR2(:));

    S.R2SumSq = sum(DR2(:).^2);


    % Regularization parameter agreement.

    S.LambdaExact = nnz(SameLambda);

    S.LambdaMax = max(DLambda(:));


    % R2 agreement conditional on identical lambda.

    DSame = DR2(SameLambda);

    S.NumSameLambda = numel(DSame);

    if ~isempty(DSame)

        S.SameLambdaMax = max(DSame);

        S.SameLambdaSumAbs = sum(DSame);

        S.SameLambdaSumSq = sum(DSame.^2);
    end


    % Identify differing regularization parameters.

    Idx = find(DifferentLambda);

    S.NumDifferentLambda = numel(Idx);

    LambdaGrid = double(LambdaGrid(:));

    GridTolerance = 1e-10;

    for j = 1:numel(Idx)

        CurrentIdx = Idx(j);

        [~,GridA] = min(abs( ...
            log(LambdaGrid)-log(LA(CurrentIdx))));

        [~,GridB] = min(abs( ...
            log(LambdaGrid)-log(LB(CurrentIdx))));

        ValidA = abs(log(LambdaGrid(GridA)) ...
            -log(LA(CurrentIdx))) <= GridTolerance;

        ValidB = abs(log(LambdaGrid(GridB)) ...
            -log(LB(CurrentIdx))) <= GridTolerance;

        if ValidA && ValidB && abs(GridA-GridB) == 1

            S.NumAdjacentLambda = ...
                S.NumAdjacentLambda+1;
        end
    end


    % Numerical summary.

    PrintSummary(S);


    % Detailed lambda mismatch diagnostics.

    if ~isempty(Idx)

        fprintf('\nDiffering lambda selections:\n');

        for j = 1:numel(Idx)

            CurrentIdx = Idx(j);

            [k,o,t,s,d] = ind2sub( ...
                size(LA),CurrentIdx);

            [~,GridA] = min(abs( ...
                log(LambdaGrid)-log(LA(CurrentIdx))));

            [~,GridB] = min(abs( ...
                log(LambdaGrid)-log(LB(CurrentIdx))));

            fprintf('\nMismatch %d/%d\n', ...
                j,numel(Idx));

            fprintf('  K: %d\n',KValues(k));

            fprintf('  Outer split: %d\n',o);

            fprintf('  Factor: %s\n',FactorNames{t});

            fprintf('  Session: %s\n',SessionNames{s});

            fprintf('  Filter: %s\n',FilterNames{d});

            fprintf('  Lambda A: %.16g\n',LA(CurrentIdx));

            fprintf('  Lambda B: %.16g\n',LB(CurrentIdx));

            fprintf('  Lambda grid indices: %d vs %d\n', ...
                GridA,GridB);

            fprintf('  Grid index difference: %d\n', ...
                abs(GridA-GridB));

            fprintf('  R2 A: %.16g\n',R2A(CurrentIdx));

            fprintf('  R2 B: %.16g\n',R2B(CurrentIdx));

            fprintf('  Absolute R2 difference: %.16g\n', ...
                DR2(CurrentIdx));
        end
    end


    % Largest R2 discrepancy, regardless of lambda.

    [MaxDifference,MaxIdx] = max(DR2(:));

    [k,o,t,s,d] = ind2sub(size(DR2),MaxIdx);

    fprintf('\nLargest R2 discrepancy:\n');

    fprintf('  K: %d\n',KValues(k));

    fprintf('  Outer split: %d\n',o);

    fprintf('  Factor: %s\n',FactorNames{t});

    fprintf('  Session: %s\n',SessionNames{s});

    fprintf('  Filter: %s\n',FilterNames{d});

    fprintf('  R2 A: %.16g\n',R2A(MaxIdx));

    fprintf('  R2 B: %.16g\n',R2B(MaxIdx));

    fprintf('  Absolute difference: %.16g\n', ...
        MaxDifference);

    fprintf('  Identical lambda: %d\n', ...
        SameLambda(MaxIdx));

end


function G = AccumulateSummary(G,S)

    G.Num = G.Num+S.Num;

    G.R2Exact = G.R2Exact+S.R2Exact;

    G.R2Max = max(G.R2Max,S.R2Max);

    G.R2SumAbs = G.R2SumAbs+S.R2SumAbs;

    G.R2SumSq = G.R2SumSq+S.R2SumSq;

    G.LambdaExact = G.LambdaExact+S.LambdaExact;

    G.LambdaMax = max(G.LambdaMax,S.LambdaMax);

    G.NumSameLambda = ...
        G.NumSameLambda+S.NumSameLambda;

    G.SameLambdaMax = ...
        max(G.SameLambdaMax,S.SameLambdaMax);

    G.SameLambdaSumAbs = ...
        G.SameLambdaSumAbs+S.SameLambdaSumAbs;

    G.SameLambdaSumSq = ...
        G.SameLambdaSumSq+S.SameLambdaSumSq;

    G.NumDifferentLambda = ...
        G.NumDifferentLambda+S.NumDifferentLambda;

    G.NumAdjacentLambda = ...
        G.NumAdjacentLambda+S.NumAdjacentLambda;

end


function PrintSummary(S)

    fprintf('\nR2 comparison:\n');

    fprintf('  Exact matches: %d/%d (%.9f%%)\n', ...
        S.R2Exact,S.Num,100*S.R2Exact/S.Num);

    fprintf('  Maximum absolute difference: %.16g\n', ...
        S.R2Max);

    fprintf('  Mean absolute difference: %.16g\n', ...
        S.R2SumAbs/S.Num);

    fprintf('  RMSE: %.16g\n', ...
        sqrt(S.R2SumSq/S.Num));


    fprintf('\nLambda comparison:\n');

    fprintf('  Exact matches: %d/%d (%.9f%%)\n', ...
        S.LambdaExact,S.Num, ...
        100*S.LambdaExact/S.Num);

    fprintf('  Maximum absolute difference: %.16g\n', ...
        S.LambdaMax);

    fprintf('  Different selections: %d\n', ...
        S.NumDifferentLambda);

    fprintf('  Adjacent grid selections: %d/%d\n', ...
        S.NumAdjacentLambda,S.NumDifferentLambda);


    fprintf('\nR2 comparison with identical lambda:\n');

    fprintf('  Number of comparisons: %d\n', ...
        S.NumSameLambda);

    if S.NumSameLambda > 0

        fprintf('  Maximum absolute difference: %.16g\n', ...
            S.SameLambdaMax);

        fprintf('  Mean absolute difference: %.16g\n', ...
            S.SameLambdaSumAbs/S.NumSameLambda);

        fprintf('  RMSE: %.16g\n', ...
            sqrt(S.SameLambdaSumSq/S.NumSameLambda));
    end

end