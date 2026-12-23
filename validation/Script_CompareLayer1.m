% Script_CompareLayer1
%
% Compare historical and reproduced Paper 3 Layer 1 results.
%
% Validation includes:
%   - Metadata and participant ordering
%   - Spectral cutoff and fraction consistency
%   - Completion and numerical integrity
%   - Historical raw R2 reproducibility
%   - Full-band low/high equivalence
%   - Cross-layer consistency with Layer 2
%
% Read-only: no source archives are modified.


%% 1. Paths

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility';

HistoricalFile = fullfile( ...
    '/Users/bolton/Desktop/GSP_Paper3', ...
    'Results','FinalResults','Layer1_Parcellation.mat');

ReproducedDir = fullfile(Root,'Results');

Layer2File = fullfile(ReproducedDir, ...
    'Paper3_Property_NormalizedFiberDensity.mat');

assert(isfile(HistoricalFile));
assert(isfile(Layer2File));


%% 2. Historical archive

H = load(HistoricalFile,'FinalResults');

H = H.FinalResults;

ScaleIndices = 1:4;

CoverageNames = {'NoSubcortex','WithSubcortex'};

ExpectedRegions = [ ...
     68,114,216,446; ...
    126,172,274,504];

ExpectedFactors = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};

TargetFractions = 0.025:0.025:1;

ExpectedSize = [40,100,4,2,2];

ResultFields = {'R2','R2_Cova','LambdaOpt'};

assert(isequal( ...
    double(H.ScaleIndices(:)),ScaleIndices(:)));

assert(isequal( ...
    double(H.NumRegions(:)),ExpectedRegions(1,:)'));

assert(isequal( ...
    string(H.FactorNames(:)),string(ExpectedFactors(:))));

assert(isequal( ...
    string(H.SessionNames(:)),["REST1";"REST2"]));

assert(isequal( ...
    lower(string(H.FilterNames(:))),["low";"high"]));

assert(numel(H.SubjectIndices) == 875);

assert(numel(unique(H.SubjectIndices)) == 875);

fprintf('Historical archive:\n%s\n\n',HistoricalFile);

fprintf('Historical metadata checks passed.\n');

fprintf('Participants: %d\n',numel(H.SubjectIndices));

fprintf('Parcellation configurations: 8\n');

fprintf('Spectral fractions: %d\n',numel(TargetFractions));

fprintf(['Historical archive contains raw R2 only.\n' ...
    'Historical adjusted R2 and lambda comparisons ' ...
    'are unavailable.\n']);


%% 3. Initialize comparison containers

Comparison = struct();

AllDelta = zeros(0,1);

AllExact = false(0,1);

AllRuntime = zeros(0,1);

ReferencePredOpts = [];

Scale3Reference = [];

NumConfigurations = 8;

Rows = cell(NumConfigurations,1);

RowIndex = 0;

TotalFiniteResults = zeros(1,numel(ResultFields));


%% 4. Compare all parcellation configurations

for c = 1:numel(CoverageNames)

    Coverage = CoverageNames{c};

    HistoricalConfigurations = H.Scale.(Coverage);

    assert(numel(HistoricalConfigurations) == 4);

    for s = ScaleIndices

        RowIndex = RowIndex + 1;

        R = ExpectedRegions(c,s);

        ConfigurationName = sprintf('Scale%d',s);

        if c == 2

            ConfigurationName = ...
                [ConfigurationName,'_WithSC'];
        end

        File = fullfile(ReproducedDir, ...
            ['Paper3_',ConfigurationName,'.mat']);

        assert(isfile(File), ...
            'Missing reproduced archive: %s',File);

        N = load(File,'Results','Cfg','PredOpts');

        A = HistoricalConfigurations{s};

        B = N.Results;

        fprintf('\n========================================\n');

        fprintf('Configuration: %s\n',ConfigurationName);

        fprintf('========================================\n');

        fprintf('Regions: %d\n',R);

        fprintf('FC features: %d\n',R*(R-1)/2);


        %% 4.1. Metadata

        assert(B.Scale == s);

        assert(B.NumRegions == R);

        assert(N.Cfg.Atlas.IsCortexOnly == (c == 1));

        assert(isequal( ...
            double(H.SubjectIndices(:)), ...
            double(B.SubjectIndices(:))), ...
            'Participant identities or ordering differ.');

        assert(isequal( ...
            string(H.FactorNames(:)), ...
            string(B.FactorNames(:))));

        assert(isequal( ...
            string(N.Cfg.Tasks.Names(:)), ...
            string(H.SessionNames(:))));

        assert(N.PredOpts.NumOuterSplits == 100);

        assert(N.PredOpts.NumInnerFolds == 3);

        assert(numel(N.PredOpts.Lambda) == 400);

        assert(~N.PredOpts.IncludeIntercept);

        if isempty(ReferencePredOpts)

            ReferencePredOpts = N.PredOpts;

        else

            assert(isequaln( ...
                ReferencePredOpts,N.PredOpts), ...
                'Prediction settings differ across scales.');
        end

        fprintf('Metadata and prediction settings: PASSED\n');


        %% 4.2. Spectral sampling

        ExpectedK = round(TargetFractions*R);

        ExpectedK = max(1,min(R,ExpectedK));

        assert(numel(unique(ExpectedK)) == 40);

        assert(isequal( ...
            double(A.KValues(:)),ExpectedK(:)));

        assert(isequal( ...
            double(B.KValues(:)),ExpectedK(:)));

        assert(isequal( ...
            double(A.KValues(:)),double(B.KValues(:))));

        assert(max(abs( ...
            double(B.TargetSpectralFractions(:)) ...
            - TargetFractions(:))) < 1e-12);

        ExpectedActualFractions = ExpectedK/R;

        HistoricalFractionError = max(abs( ...
            double(A.SpectralFractions(:)) ...
            - ExpectedActualFractions(:)));

        ReproducedFractionError = max(abs( ...
            double(B.ActualSpectralFractions(:)) ...
            - ExpectedActualFractions(:)));

        FractionDifference = max(abs( ...
            double(A.SpectralFractions(:)) ...
            - double(B.ActualSpectralFractions(:))));

        assert(HistoricalFractionError < 1e-12);

        assert(ReproducedFractionError < 1e-12);

        assert(FractionDifference < 1e-12);

        fprintf('Spectral cutoff checks: PASSED\n');

        fprintf('K range: %d-%d\n', ...
            B.KValues(1),B.KValues(end));

        fprintf('Maximum actual fraction difference: %.16g\n', ...
            FractionDifference);


        %% 4.3. Completion and archive integrity

        assert(islogical(B.Completed));

        assert(numel(B.Completed) == 40);

        assert(all(B.Completed(:)));

        assert(numel(B.Runtime) == 40);

        assert(all(isfinite(B.Runtime(:))));

        assert(all(B.Runtime(:) >= 0));

        assert(isequal(size(A.R2),ExpectedSize));

        assert(all(isfinite(A.R2(:))));

        for f = 1:numel(ResultFields)

            Field = ResultFields{f};

            X = B.(Field);

            assert(isequal(size(X),ExpectedSize), ...
                'Unexpected dimensions for %s.',Field);

            assert(all(isfinite(X(:))), ...
                'Nonfinite entries detected in %s.',Field);

            TotalFiniteResults(f) = ...
                TotalFiniteResults(f) + numel(X);

            if strcmp(Field,'LambdaOpt')

                assert(all(X(:) > 0));

                assert(all(ismember( ...
                    double(X(:)), ...
                    double(N.PredOpts.Lambda(:)))), ...
                    'Lambda selection outside grid.');
            end
        end

        fprintf('Completion and numerical integrity: PASSED\n');

        fprintf('Completed cutoffs: %d/40\n', ...
            nnz(B.Completed));

        fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
            sum(B.Runtime(:)));

        AllRuntime = [AllRuntime;B.Runtime(:)];


        %% 4.4. Historical raw R2 comparison

        Stats = CompareArrays(A.R2,B.R2);

        PrintComparison('Historical raw R2',Stats);

        Delta = abs(double(A.R2)-double(B.R2));

        AllDelta = [AllDelta;Delta(:)];

        AllExact = [AllExact;A.R2(:) == B.R2(:)];

        Comparison.(ConfigurationName).R2 = Stats;


        %% 4.5. Largest historical discrepancy

        [MaxDelta,MaxIndex] = max(Delta(:));

        [k,no,f,session,direction] = ...
            ind2sub(ExpectedSize,MaxIndex);

        fprintf('\nLargest R2 discrepancy:\n');

        fprintf('  K: %d\n',B.KValues(k));

        fprintf('  Nominal spectral fraction: %.6f\n', ...
            B.TargetSpectralFractions(k));

        fprintf('  Actual spectral fraction: %.6f\n', ...
            B.ActualSpectralFractions(k));

        fprintf('  Outer split: %d\n',no);

        fprintf('  Factor: %s\n',B.FactorNames{f});

        fprintf('  Session: %s\n',H.SessionNames{session});

        fprintf('  Direction: %s\n',H.FilterNames{direction});

        fprintf('  Historical R2: %.16g\n',A.R2(MaxIndex));

        fprintf('  Reproduced R2: %.16g\n',B.R2(MaxIndex));

        fprintf('  Absolute difference: %.16g\n',MaxDelta);


        %% 4.6. Cutoff-specific discrepancies

        % Identify whether numerical differences are
        % isolated or distributed across the spectrum.

        DeltaByK = reshape(Delta,40,[]);

        MeanByK = mean(DeltaByK,2);

        MaxByK = max(DeltaByK,[],2);

        RMSEByK = sqrt(mean(DeltaByK.^2,2));

        Comparison.(ConfigurationName).ByCutoff = table( ...
            B.KValues(:), ...
            B.TargetSpectralFractions(:), ...
            B.ActualSpectralFractions(:), ...
            MeanByK,MaxByK,RMSEByK, ...
            'VariableNames', ...
            {'K','TargetFraction','ActualFraction', ...
             'MeanAbs','MaxAbs','RMSE'});

        [~,Order] = sort(MaxByK,'descend');

        fprintf('\nFive cutoffs with largest discrepancies:\n');

        fprintf('%6s %12s %14s %14s\n', ...
            'K','Fraction','MeanAbs','MaxAbs');

        for j = 1:5

            k = Order(j);

            fprintf('%6d %12.6f %14.6e %14.6e\n', ...
                B.KValues(k), ...
                B.ActualSpectralFractions(k), ...
                MeanByK(k),MaxByK(k));
        end


        %% 4.7. Full-band low/high equivalence

        assert(B.KValues(end) == R);

        fprintf('\nFull-band low/high equivalence:\n');

        FullBandHistorical = CompareArrays( ...
            A.R2(end,:,:,:,1), ...
            A.R2(end,:,:,:,2));

        PrintComparison( ...
            'Historical full-band R2', ...
            FullBandHistorical);

        assert(FullBandHistorical.MaxAbs == 0, ...
            'Historical full-band predictions differ.');

        for f = 1:numel(ResultFields)

            Field = ResultFields{f};

            X = B.(Field);

            FullBand = CompareArrays( ...
                X(end,:,:,:,1), ...
                X(end,:,:,:,2));

            PrintComparison( ...
                ['Reproduced full-band ',Field], ...
                FullBand);

            assert(FullBand.MaxAbs == 0, ...
                'Reproduced full-band %s differs.',Field);

            Comparison.(ConfigurationName).FullBand.(Field) ...
                = FullBand;
        end

        fprintf('Full-band equivalence: PASSED\n');


        %% 4.8. Store summary

        Rows{RowIndex} = struct( ...
            'Name',ConfigurationName, ...
            'Regions',R, ...
            'N',Stats.N, ...
            'Exact',Stats.Exact, ...
            'MeanAbs',Stats.MeanAbs, ...
            'MaxAbs',Stats.MaxAbs, ...
            'RMSE',Stats.RMSE, ...
            'Runtime',sum(B.Runtime(:)));

        if s == 3 && c == 1

            Scale3Reference = N;
        end

        clear N A B X Delta DeltaByK;

    end
end


%% 5. Global historical comparison

assert(RowIndex == NumConfigurations);

assert(numel(AllDelta) == 512000);

assert(numel(AllExact) == 512000);

assert(all(TotalFiniteResults == 512000));

fprintf('\n========================================\n');

fprintf('GLOBAL HISTORICAL COMPARISON\n');

fprintf('========================================\n');

fprintf('%-20s %7s %9s %9s %13s %13s %13s\n', ...
    'Configuration','Regions','N','Exact', ...
    'MeanAbs','MaxAbs','RMSE');

for j = 1:numel(Rows)

    Row = Rows{j};

    fprintf('%-20s %7d %9d %9d %13.6e %13.6e %13.6e\n', ...
        Row.Name,Row.Regions,Row.N,Row.Exact, ...
        Row.MeanAbs,Row.MaxAbs,Row.RMSE);
end

Global = struct();

Global.N = numel(AllDelta);

Global.Exact = nnz(AllExact);

Global.ExactPercentage = ...
    100*Global.Exact/Global.N;

Global.MeanAbs = mean(AllDelta);

Global.MaxAbs = max(AllDelta);

Global.RMSE = sqrt(mean(AllDelta.^2));

Comparison.Global = Global;

PrintComparison('Global historical raw R2',Global);

fprintf('\nTotal finite reproduced results:\n');

for f = 1:numel(ResultFields)

    fprintf('  %s: %d\n', ...
        ResultFields{f},TotalFiniteResults(f));
end

fprintf('  Total: %d\n',sum(TotalFiniteResults));

fprintf('\nTotal cumulative cutoff runtime: %.2f seconds\n', ...
    sum(AllRuntime));

fprintf('Total cumulative cutoff runtime: %.4f hours\n', ...
    sum(AllRuntime)/3600);


%% 6. Cross-layer consistency with Layer 2

fprintf('\n========================================\n');

fprintf('CROSS-LAYER REFERENCE COMPARISON\n');

fprintf('Layer 1 Scale 3 cortex vs Layer 2 NFD\n');

fprintf('========================================\n');

assert(~isempty(Scale3Reference));

L2 = load(Layer2File,'Results','PredOpts','Cfg');

A = Scale3Reference.Results;

B = L2.Results;


%% 6.1. Metadata and prediction settings

assert(A.Scale == 3);

assert(A.NumRegions == 216);

assert(B.PropertyIndex == 3);

assert(strcmp(B.PropertyName,'NormalizedFiberDensity'));

assert(L2.Cfg.Atlas.IsCortexOnly);

assert(isequal( ...
    double(A.SubjectIndices(:)), ...
    double(B.SubjectIndices(:))));

assert(isequal( ...
    string(A.FactorNames(:)), ...
    string(B.FactorNames(:))));

assert(isequaln( ...
    Scale3Reference.PredOpts,L2.PredOpts), ...
    'Layer 1 and Layer 2 prediction settings differ.');

assert(all(A.Completed(:)));

assert(all(B.Completed(:)));

fprintf('Cross-layer metadata checks: PASSED\n');


%% 6.2. Identify matching spectral cutoffs

[SharedK,IndexL1,IndexL2] = intersect( ...
    double(A.KValues(:)), ...
    double(B.KValues(:)), ...
    'stable');

assert(~isempty(SharedK));

assert(SharedK(end) == 216);

assert(isequal( ...
    double(A.KValues(IndexL1(:))), ...
    double(B.KValues(IndexL2(:)))));

fprintf('Shared spectral cutoffs: %d\n',numel(SharedK));

fprintf('Shared K values:\n');

disp(SharedK(:)');

fprintf('Expected comparisons per field: %d\n', ...
    numel(SharedK)*100*4*2*2);


%% 6.3. Compare prediction results

for f = 1:numel(ResultFields)

    Field = ResultFields{f};

    X = A.(Field);

    Y = B.(Field);

    X = X(IndexL1,:,:,:,:);

    Y = Y(IndexL2,:,:,:,:);

    Stats = CompareArrays(X,Y);

    PrintComparison( ...
        ['Cross-layer ',Field],Stats);

    Comparison.CrossLayer.(Field) = Stats;
end


%% 6.4. Inspect differing lambda selections

LambdaA = A.LambdaOpt(IndexL1,:,:,:,:);

LambdaB = B.LambdaOpt(IndexL2,:,:,:,:);

R2A = A.R2(IndexL1,:,:,:,:);

R2B = B.R2(IndexL2,:,:,:,:);

AdjustedA = A.R2_Cova(IndexL1,:,:,:,:);

AdjustedB = B.R2_Cova(IndexL2,:,:,:,:);

SameLambda = LambdaA == LambdaB;

DifferentLambda = find(~SameLambda);

fprintf('\nCross-layer lambda discrepancies: %d\n', ...
    numel(DifferentLambda));

if any(SameLambda(:))

    Stats = CompareArrays( ...
        R2A(SameLambda),R2B(SameLambda));

    PrintComparison( ...
        'Cross-layer R2 with identical lambda',Stats);

    Stats = CompareArrays( ...
        AdjustedA(SameLambda),AdjustedB(SameLambda));

    PrintComparison( ...
        'Cross-layer adjusted R2 with identical lambda', ...
        Stats);
end

LambdaGrid = double(L2.PredOpts.Lambda(:));

NumAdjacent = 0;

for j = 1:numel(DifferentLambda)

    idx = DifferentLambda(j);

    [k,no,f,session,direction] = ...
        ind2sub(size(LambdaA),idx);

    [~,GridA] = min(abs( ...
        log(LambdaGrid)-log(LambdaA(idx))));

    [~,GridB] = min(abs( ...
        log(LambdaGrid)-log(LambdaB(idx))));

    GridDifference = abs(GridA-GridB);

    NumAdjacent = NumAdjacent + (GridDifference == 1);

    fprintf('\nMismatch %d/%d\n', ...
        j,numel(DifferentLambda));

    fprintf('  K: %d\n',SharedK(k));

    fprintf('  Outer split: %d\n',no);

    fprintf('  Factor: %s\n',A.FactorNames{f});

    fprintf('  Session: %s\n',H.SessionNames{session});

    fprintf('  Direction: %s\n',H.FilterNames{direction});

    fprintf('  Lambda L1: %.16g\n',LambdaA(idx));

    fprintf('  Lambda L2: %.16g\n',LambdaB(idx));

    fprintf('  Grid indices: %d vs %d\n',GridA,GridB);

    fprintf('  Grid index difference: %d\n',GridDifference);

    fprintf('  R2 L1: %.16g\n',R2A(idx));

    fprintf('  R2 L2: %.16g\n',R2B(idx));

    fprintf('  Absolute R2 difference: %.16g\n', ...
        abs(R2A(idx)-R2B(idx)));
end

fprintf('\nAdjacent-grid selections: %d/%d\n', ...
    NumAdjacent,numel(DifferentLambda));


%% 7. Final summary

fprintf('\n========================================\n');

fprintf('LAYER 1 VALIDATION SUMMARY\n');

fprintf('========================================\n');

fprintf('Parcellation configurations: 8/8\n');

fprintf('Completed cutoff/configurations: 320/320\n');

fprintf('Historical R2 comparisons: %d\n',Global.N);

fprintf('Mean absolute R2 difference: %.16g\n', ...
    Global.MeanAbs);

fprintf('Maximum absolute R2 difference: %.16g\n', ...
    Global.MaxAbs);

fprintf('R2 RMSE: %.16g\n',Global.RMSE);

fprintf('Cross-layer shared cutoffs: %d\n',numel(SharedK));

fprintf('Cross-layer lambda discrepancies: %d\n', ...
    numel(DifferentLambda));

fprintf('\nAll archive integrity checks passed.\n');

fprintf('All metadata checks passed.\n');

fprintf('All full-band equivalence checks passed.\n');

fprintf(['Numerical reproducibility statistics are ' ...
    'available for review.\n']);

fprintf('No source archives were modified.\n');

%% 8. Additional Scale 4 diagnostics

for c = 1:2

    HistoricalConfigurations = ...
        H.Scale.(CoverageNames{c});

    if iscell(HistoricalConfigurations)

        A = HistoricalConfigurations{4};

    else

        A = HistoricalConfigurations(4);

    end

    ConfigurationName = 'Scale4';

    if c == 2

        ConfigurationName = 'Scale4_WithSC';

    end

    N = load(fullfile(ReproducedDir, ...
        ['Paper3_',ConfigurationName,'.mat']), ...
        'Results');

    B = N.Results;

    Delta = double(B.R2)-double(A.R2);

    AbsDelta = abs(Delta);

    fprintf('\n========================================\n');
    fprintf('%s: Additional diagnostics\n', ...
        ConfigurationName);
    fprintf('========================================\n');

    %% Distribution of individual discrepancies

    Thresholds = [1e-10,1e-9,1e-8,1e-7, ...
        1e-6,1e-5,1e-4,1e-3];

    fprintf('\nDiscrepancy distribution:\n');

    for t = Thresholds

        Count = nnz(AbsDelta(:) > t);

        fprintf('Delta > %.0e: %d/%d (%.6f%%)\n', ...
            t,Count,numel(Delta), ...
            100*Count/numel(Delta));

    end

    fprintf('\nAbsolute discrepancy percentiles:\n');

    disp(prctile(AbsDelta(:), ...
        [50,90,95,99,99.9,99.99,100]));

    %% Impact on average prediction curves

    MeanHistorical = mean(double(A.R2),2);

    MeanReproduced = mean(double(B.R2),2);

    MeanDelta = MeanReproduced-MeanHistorical;

    fprintf('\nAverage prediction curves:\n');

    fprintf('Number of curve points: %d\n', ...
        numel(MeanDelta));

    fprintf('Mean absolute difference: %.16g\n', ...
        mean(abs(MeanDelta(:))));

    fprintf('Maximum absolute difference: %.16g\n', ...
        max(abs(MeanDelta(:))));

    fprintf('RMSE: %.16g\n', ...
        sqrt(mean(MeanDelta(:).^2)));

    %% Factor-specific curve differences

    fprintf('\nFactor-specific curve differences:\n');

    for f = 1:4

        D = MeanDelta(:,:,f,:,:);

        fprintf('%-18s MeanAbs: %.6e MaxAbs: %.6e\n', ...
            B.FactorNames{f}, ...
            mean(abs(D(:))),max(abs(D(:))));

    end

    %% Full-band historical reproducibility

    D = Delta(end,:,:,:,:);

    fprintf('\nFull-band historical comparison:\n');

    fprintf('Mean absolute difference: %.16g\n', ...
        mean(abs(D(:))));

    fprintf('Maximum absolute difference: %.16g\n', ...
        max(abs(D(:))));

end



%% Local functions

function Stats = CompareArrays(A,B)

    assert(isequal(size(A),size(B)), ...
        'Array dimensions differ.');

    A = double(A(:));

    B = double(B(:));

    assert(~isempty(A));

    assert(all(isfinite(A)));

    assert(all(isfinite(B)));

    Delta = abs(A-B);

    Stats = struct();

    Stats.N = numel(A);

    Stats.Exact = nnz(A == B);

    Stats.ExactPercentage = ...
        100*Stats.Exact/Stats.N;

    Stats.MeanAbs = mean(Delta);

    Stats.MaxAbs = max(Delta);

    Stats.RMSE = sqrt(mean(Delta.^2));

end


function PrintComparison(Label,Stats)

    fprintf('\n%s comparison:\n',Label);

    fprintf('  Number of comparisons: %d\n',Stats.N);

    fprintf('  Exact matches: %d/%d (%.9f%%)\n', ...
        Stats.Exact,Stats.N,Stats.ExactPercentage);

    fprintf('  Maximum absolute difference: %.16g\n', ...
        Stats.MaxAbs);

    fprintf('  Mean absolute difference: %.16g\n', ...
        Stats.MeanAbs);

    fprintf('  RMSE: %.16g\n',Stats.RMSE);

end