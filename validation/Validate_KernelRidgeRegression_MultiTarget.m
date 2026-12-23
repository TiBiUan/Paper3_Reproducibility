% Validate_KernelRidgeRegression_MultiTarget
%
% Description:
%   Validates nested multi-target kernel ridge regression
%   against the historical implementation and an
%   independent direct-solve implementation.
%
%   Synthetic validation assesses numerical agreement,
%   target-specific regularization selection, optional
%   prediction storage, covariate independence, numerical
%   precision and input validation.
%
%   Empirical validation uses full-spectrum functional
%   connectivity kernels from REST1 and REST2, the
%   complete participant cohort and archived prediction
%   partitions.
%
%   Four evaluation conventions are compared using
%   identical held-out empirical predictions:
%
%       1. Unadjusted R2.
%       2. Historical FD-adjusted R2.
%       3. Intercept-inclusive FD-adjusted R2.
%       4. Centered-FD-adjusted R2 without intercept.
%
% Notes:
%   - Independent KRR validation uses direct linear
%     solves rather than eigendecomposition.
%   - Historical comparisons require exact agreement.
%   - Independent comparisons use numerical tolerances.
%   - Covariate sensitivity analyses are descriptive.
%   - Empirical predictions are genuine held-out
%     predictions obtained from fitted KRR models.
%   - Full-spectrum FC kernels provide a representative
%     empirical baseline, not a complete validation of
%     the methodological layer pipelines.
%
% Dependencies:
%   GSPTB_KernelRidgeRegression_MultiTarget
%   GSPTB_KernelRidgeRegression_MultiTarget_Original
%   GSPTB_ComputeR2
%   GSPTB_ComputeR2_Original
%   GSPTB_ComputeR2_Covariate
%   GSPTB_ComputeR2_Covariate_Original
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadPredictionSplits
%   GSPTB_ComputeRegionalFeatures
%   y_regress_ss



%% 1. Initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RunEmpirical = true;

RunFullEmpirical = true;

RunEmpiricalDirect = true;

Timer = tic;

rng(42,'twister');

Tol = 1e-10;

EmpiricalTol = 1e-8;

TestsPassed = 0;

NumTests = 15;



%% 2. Synthetic data preparation

S = 60;

T = 4;

NumOuter = 5;

NumInner = 3;

% Generate a positive-semidefinite subject kernel.
Features = randn(S,20);

Features = Features./sqrt(sum(Features.^2,2));

Ker = Features*Features';

% Generate targets with distinct signal-to-noise ratios.
Signal = Features*randn(20,T);

Signal = Signal./std(Signal,0,1);

Noise = randn(S,T);

NoiseLevels = [0.05,0.5,1,3];

B = Signal+Noise.*NoiseLevels;

% Construct synthetic evaluation covariates.
Covariate = 0.05+0.3*rand(S,1);

% Generate predefined nested partitions.
Splits = CreateSyntheticSplits(S,NumOuter,NumInner);

% Define prediction options.
PredOpts.Lambda = logspace(-4,3,40);

PredOpts.NumOuterSplits = NumOuter;

PredOpts.NumInnerFolds = NumInner;

PredOpts.Splits = Splits;

PredOpts.Covariate = Covariate;



%% 3. Test 1: Output dimensions and finite results

[Results,Predictions] = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,PredOpts);

ExpectedSize = [NumOuter,T];

ResultFields = {'R2','R2_Cova','LambdaOpt'};

for f = 1:numel(ResultFields)

    Values = Results.(ResultFields{f});

    assert(isequal(size(Values),ExpectedSize), ...
        'Unexpected result dimensions.');

    assert(all(isfinite(Values(:))), ...
        'Nonfinite synthetic results.');
end

assert(isequal(size(Predictions),[NumOuter,1]), ...
    'Unexpected prediction cell dimensions.');

for no = 1:NumOuter

    ExpectedSize = [numel(Splits.leftout{no}),T];

    assert(isequal(size(Predictions{no}),ExpectedSize), ...
        'Unexpected held-out prediction dimensions.');

    assert(all(isfinite(Predictions{no}(:))), ...
        'Nonfinite held-out predictions.');
end

assert(all(ismember(Results.LambdaOpt(:), ...
    PredOpts.Lambda)), ...
    'Selected regularization is outside the supplied grid.');

TestsPassed = TestsPassed+1;

fprintf('Test 1: Output dimensions -- PASS\n');



%% 4. Test 2: Exact historical agreement

Original = ...
    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
    Ker,B,PredOpts);

HistoricalError = CompareResults(Results,Original,0);

TestsPassed = TestsPassed+1;

fprintf('Test 2: Historical agreement -- PASS\n');



%% 5. Test 3: Independent direct-solve KRR

[Direct,DirectPredictions,DirectScores] = ...
    DirectNestedKRR(Ker,B,PredOpts);

DirectError = CompareResults(Results,Direct,Tol);

DirectPredictionError = ComparePredictions( ...
    Predictions,DirectPredictions,Tol);

TestsPassed = TestsPassed+1;

fprintf('Test 3: Independent direct-solve KRR -- PASS\n');



%% 6. Test 4: Target-specific regularization selection

TargetSelectionCount = 0;

SelectionMaxLoss = 0;

for no = 1:NumOuter

    for t = 1:T

        Scores = mean(DirectScores{no}(:,:,t),1);

        SelectedIndex = find( ...
            PredOpts.Lambda == Results.LambdaOpt(no,t),1);

        BestScore = max(Scores);

        SelectionLoss = BestScore-Scores(SelectedIndex);

        assert(SelectionLoss <= Tol, ...
            'Selected regularization is not optimal.');

        SelectionMaxLoss = max( ...
            SelectionMaxLoss,SelectionLoss);

        TargetSelectionCount = TargetSelectionCount+1;
    end
end

% Verify that targets are fitted independently.
% Fitting one target at a time must reproduce the
% corresponding multi-target results.
SingleTargetError = 0;

SingleTargetPredictionError = 0;

for t = 1:T

    [SingleResult,SinglePrediction] = ...
        GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B(:,t),PredOpts);

    Expected.R2 = Results.R2(:,t);

    Expected.R2_Cova = Results.R2_Cova(:,t);

    Expected.LambdaOpt = Results.LambdaOpt(:,t);

    Error = CompareResults(SingleResult,Expected,Tol);

    SingleTargetError = max(SingleTargetError,Error);

    ExpectedPrediction = cell(NumOuter,1);

    for no = 1:NumOuter

        ExpectedPrediction{no} = Predictions{no}(:,t);
    end

    Error = ComparePredictions( ...
        SinglePrediction,ExpectedPrediction,Tol);

    SingleTargetPredictionError = max( ...
        SingleTargetPredictionError,Error);
end

% Record whether the synthetic targets actually
% selected distinct regularization values.
DistinctLambdaCount = zeros(NumOuter,1);

for no = 1:NumOuter

    DistinctLambdaCount(no) = ...
        numel(unique(Results.LambdaOpt(no,:)));
end

assert(any(DistinctLambdaCount > 1), ...
    'Synthetic targets did not exercise distinct lambdas.');

TestsPassed = TestsPassed+1;

fprintf('Test 4: Target-specific selection -- PASS\n');



%% 7. Test 5: First-maximum tie handling

% A zero kernel yields identical zero predictions
% for every regularization parameter.
KerZero = zeros(S);

TieOpts = PredOpts;

TieOpts.Lambda = [10,0.1,1,100];

TieResults = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    KerZero,B,TieOpts);

assert(all(TieResults.LambdaOpt(:) == TieOpts.Lambda(1)), ...
    'Regularization ties did not select the first maximum.');

TestsPassed = TestsPassed+1;

fprintf('Test 5: First-maximum tie handling -- PASS\n');



%% 8. Test 6: Single-outer-split execution

RestrictedComparisons = 0;

for no = 1:NumOuter

    [Restricted,RestrictedPredictions] = ...
        GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,PredOpts,no);

    OtherRows = setdiff(1:NumOuter,no);

    for f = 1:numel(ResultFields)

        Field = ResultFields{f};

        Values = Restricted.(Field);

        Expected = Results.(Field);

        assert(isequal(Values(no,:),Expected(no,:)), ...
            'Restricted execution changed selected results.');

        assert(all(isnan(Values(OtherRows,:)),'all'), ...
            'Unprocessed result rows are not NaN.');
    end

    assert(isequal(RestrictedPredictions{no}, ...
        Predictions{no}), ...
        'Restricted execution changed predictions.');

    assert(all(cellfun(@isempty, ...
        RestrictedPredictions(OtherRows))), ...
        'Unprocessed prediction cells are not empty.');

    RestrictedComparisons = RestrictedComparisons+1;
end

% An empty outer index must process every split.
EmptyIndexResults = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,PredOpts,[]);

CompareResults(EmptyIndexResults,Results,0);

TestsPassed = TestsPassed+1;

fprintf('Test 6: Restricted outer execution -- PASS\n');



%% 9. Test 7: Optional prediction output

ResultsOnly = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,PredOpts);

CompareResults(ResultsOnly,Results,0);

assert(isequal(fieldnames(ResultsOnly), ...
    fieldnames(Original)), ...
    'Historical result fields were modified.');

TestsPassed = TestsPassed+1;

fprintf('Test 7: Optional prediction output -- PASS\n');



%% 10. Test 8: Independent outer metric recomputation

OuterMetricError = 0;

OuterMetricComparisons = 0;

for no = 1:NumOuter

    Indices = Splits.leftout{no};

    C = Covariate(Indices,:);

    for t = 1:T

        Actual = B(Indices,t);

        Fit = Predictions{no}(:,t);

        % Independently recompute unadjusted R2.
        ExpectedRaw = 1-norm(Fit-Actual)^2 / ...
            norm(Actual-mean(Actual))^2;

        % Independently residualize using SVD.
        Residuals = ResidualizeSVD([Fit,Actual],C);

        ExpectedAdjusted = 1- ...
            norm(Residuals(:,1)-Residuals(:,2))^2 / ...
            norm(Residuals(:,2)-mean(Residuals(:,2)))^2;

        Errors = [ ...
            abs(ExpectedRaw-Results.R2(no,t)), ...
            abs(ExpectedAdjusted-Results.R2_Cova(no,t))];

        assert(all(Errors <= Tol), ...
            'Independent outer metric recomputation failed.');

        OuterMetricError = max( ...
            OuterMetricError,max(Errors));

        OuterMetricComparisons = ...
            OuterMetricComparisons+2;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 8: Outer metric recomputation -- PASS\n');



%% 11. Test 9: Covariate independence of model fitting

AlternativeOpts = PredOpts;

AlternativeOpts.Covariate = ...
    [randn(S,1),rand(S,1)];

[Alternative,AlternativePredictions] = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,AlternativeOpts);

% Changing evaluation covariates must not affect
% model fitting or regularization selection.
assert(isequal(Alternative.LambdaOpt, ...
    Results.LambdaOpt), ...
    'Covariates changed regularization selection.');

assert(isequal(Alternative.R2,Results.R2), ...
    'Covariates changed unadjusted performance.');

ComparePredictions( ...
    AlternativePredictions,Predictions,0);

% Confirm that the alternative covariates actually
% changed the adjusted evaluation metric.
CovariateEffect = max(abs( ...
    Alternative.R2_Cova(:)-Results.R2_Cova(:)));

assert(CovariateEffect > Tol, ...
    'Alternative covariates did not change adjusted R2.');

TestsPassed = TestsPassed+1;

fprintf('Test 9: Covariate independence -- PASS\n');



%% 12. Test 10: Intercept-inclusive evaluation

InterceptOpts = PredOpts;

InterceptOpts.IncludeIntercept = true;

[InterceptResults,InterceptPredictions] = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,InterceptOpts);

assert(isequal(InterceptResults.LambdaOpt, ...
    Results.LambdaOpt), ...
    'Intercept inclusion changed regularization.');

assert(isequal(InterceptResults.R2,Results.R2), ...
    'Intercept inclusion changed unadjusted performance.');

ComparePredictions(InterceptPredictions,Predictions,0);

InterceptMetricError = 0;

for no = 1:NumOuter

    Indices = Splits.leftout{no};

    C = Covariate(Indices,:);

    X = [ones(numel(Indices),1),C];

    for t = 1:T

        Actual = B(Indices,t);

        Fit = Predictions{no}(:,t);

        Residuals = ResidualizeSVD([Fit,Actual],X);

        Expected = 1- ...
            norm(Residuals(:,1)-Residuals(:,2))^2 / ...
            norm(Residuals(:,2)-mean(Residuals(:,2)))^2;

        Error = abs( ...
            Expected-InterceptResults.R2_Cova(no,t));

        assert(Error <= Tol, ...
            'Intercept-inclusive metric mismatch.');

        InterceptMetricError = max( ...
            InterceptMetricError,Error);
    end
end

% Explicitly disabling the intercept must reproduce
% the default historical behavior.
NoInterceptOpts = PredOpts;

NoInterceptOpts.IncludeIntercept = false;

NoInterceptResults = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,NoInterceptOpts);

CompareResults(NoInterceptResults,Results,0);

TestsPassed = TestsPassed+1;

fprintf('Test 10: Intercept-inclusive evaluation -- PASS\n');



%% 13. Test 11: Kernel symmetry and rank deficiency

% Include full-rank, low-rank, identity and zero
% positive-semidefinite kernels.
LowRankFeatures = randn(S,3);

FullRankFeatures = randn(S,S);

Kernels = { ...
    Ker, ...
    LowRankFeatures*LowRankFeatures', ...
    FullRankFeatures*FullRankFeatures', ...
    eye(S), ...
    zeros(S)};

KernelHistoricalError = 0;

KernelDirectError = 0;

KernelPredictionError = 0;

KernelConfigurations = 0;

% Use a shorter, well-conditioned regularization grid.
KernelOpts = PredOpts;

KernelOpts.Lambda = logspace(-2,2,15);

for k = 1:numel(Kernels)

    CurrentKernel = Kernels{k};

    [Current,CurrentPredictions] = ...
        GSPTB_KernelRidgeRegression_MultiTarget( ...
        CurrentKernel,B,KernelOpts);

    Expected = ...
        GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
        CurrentKernel,B,KernelOpts);

    Error = CompareResults(Current,Expected,0);

    KernelHistoricalError = max( ...
        KernelHistoricalError,Error);

    [Expected,ExpectedPredictions] = ...
        DirectNestedKRR(CurrentKernel,B,KernelOpts);

    Error = CompareResults(Current,Expected,Tol);

    KernelDirectError = max(KernelDirectError,Error);

    Error = ComparePredictions( ...
        CurrentPredictions,ExpectedPredictions,Tol);

    KernelPredictionError = max( ...
        KernelPredictionError,Error);

    KernelConfigurations = KernelConfigurations+1;
end

% Small asymmetries within the documented tolerance
% are accepted without changing the outer kernel.
KerPerturbed = Ker;

KerPerturbed(1,2) = KerPerturbed(1,2)+1e-14;

Current = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    KerPerturbed,B,PredOpts);

Expected = ...
    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
    KerPerturbed,B,PredOpts);

CompareResults(Current,Expected,0);

TestsPassed = TestsPassed+1;

fprintf('Test 11: Kernel properties -- PASS\n');



%% 14. Test 12: Numerical precision conventions

PrecisionConfigurations = 0;

PrecisionError = 0;

KernelInputs = {Ker,single(Ker)};

BehaviorInputs = {B,single(B)};

CovariateInputs = {Covariate,single(Covariate)};

LambdaInputs = {PredOpts.Lambda,single(PredOpts.Lambda)};

for a = 1:2

    for b = 1:2

        for c = 1:2

            for d = 1:2

                CurrentOpts = PredOpts;

                CurrentOpts.Covariate = CovariateInputs{c};

                CurrentOpts.Lambda = LambdaInputs{d};

                Current = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
                    KernelInputs{a},BehaviorInputs{b}, ...
                    CurrentOpts);

                % Reference the exact supplied values
                % after explicit double conversion.
                ReferenceOpts = CurrentOpts;

                ReferenceOpts.Covariate = ...
                    double(CurrentOpts.Covariate);

                ReferenceOpts.Lambda = ...
                    double(CurrentOpts.Lambda);

                Expected = ...
                    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                    double(KernelInputs{a}), ...
                    double(BehaviorInputs{b}),ReferenceOpts);

                Error = CompareResults(Current,Expected,0);

                PrecisionError = max(PrecisionError,Error);

                PrecisionConfigurations = ...
                    PrecisionConfigurations+1;
            end
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 12: Numerical precision -- PASS\n');



%% 15. Test 13: Invalid inputs

KerAsymmetric = Ker;

KerAsymmetric(1,2) = KerAsymmetric(1,2)+1;

% Construct invalid prediction options.
MissingLambda = rmfield(PredOpts,'Lambda');

NegativeLambda = PredOpts;

NegativeLambda.Lambda(1) = -1;

ZeroLambda = PredOpts;

ZeroLambda.Lambda(1) = 0;

NonfiniteLambda = PredOpts;

NonfiniteLambda.Lambda(1) = Inf;

EmptyLambda = PredOpts;

EmptyLambda.Lambda = [];

WrongCovariate = PredOpts;

WrongCovariate.Covariate = Covariate(1:end-1);

NonfiniteCovariate = PredOpts;

NonfiniteCovariate.Covariate(1) = NaN;

InvalidIntercept = PredOpts;

InvalidIntercept.IncludeIntercept = 1;

WrongOuterCount = PredOpts;

WrongOuterCount.NumOuterSplits = NumOuter+1;

WrongInnerCount = PredOpts;

WrongInnerCount.NumInnerFolds = NumInner+1;

MissingSplitField = PredOpts;

MissingSplitField.Splits = ...
    rmfield(Splits,'leftout');

% An exactly singular regularized inner kernel.
SingularOpts = PredOpts;

SingularOpts.Lambda = 1;

KerSingular = -eye(S);

% Constant inner validation target.
ConstantBehavior = B;

ConstantBehavior(:,1) = 1;

InvalidCalls = { ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker(1:end-1,:),B,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B(1:end-1,:),PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker+NaN,B,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker+Inf,B,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker+1i,B,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        KerAsymmetric,B,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B+NaN,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B+Inf,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B+1i,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,MissingLambda), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,NegativeLambda), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,ZeroLambda), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,NonfiniteLambda), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,EmptyLambda), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,WrongCovariate), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,NonfiniteCovariate), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,InvalidIntercept), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,WrongOuterCount), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,WrongInnerCount), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,MissingSplitField), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,PredOpts,0), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,PredOpts,NumOuter+1), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,B,PredOpts,1.5), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,ConstantBehavior,PredOpts), ...
    @() GSPTB_KernelRidgeRegression_MultiTarget( ...
        KerSingular,B,SingularOpts)};

for k = 1:numel(InvalidCalls)

    MustFail(InvalidCalls{k});
end

NumInvalid = numel(InvalidCalls);

TestsPassed = TestsPassed+1;

fprintf('Test 13: Invalid inputs -- PASS\n');



%% 16. Test 14: Empirical historical reproducibility

if RunEmpirical

    EmpiricalTimer = tic;

    fprintf('\nEmpirical KRR validation\n');



    %% 16.1. Load empirical data and archived partitions

    Cfg = GSPTB_Paper3Config();

    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    [EmpiricalSplits,SplitInfo] = ...
        GSPTB_LoadPredictionSplits(Cfg,Data,Root);

    NumSubjects = Data.NumSubjects;

    NumRegions = Data.NumRegions;

    TargetNames = Cfg.Behavior.Names;

    SessionNames = Cfg.Tasks.Names;

    NumTargets = numel(TargetNames);

    NumSessions = numel(SessionNames);

    NumOuterEmpirical = SplitInfo.NumOuterSplits;

    NumInnerEmpirical = SplitInfo.NumInnerFolds;

    Threshold = Cfg.Data.ScrubbingThreshold;

    % Assemble the behavioral target matrix in the
    % configured target ordering.
    BEmpirical = zeros(NumSubjects,NumTargets);

    for t = 1:NumTargets

        BEmpirical(:,t) = ...
            double(Data.FactorScores.(TargetNames{t})(:));
    end

    % Assemble session-specific motion covariates
    % using the historical all-frame convention.
    FDAll = Data.FramewiseDisplacement;

    EmpiricalCovariates = cell(NumSessions,1);

    for session = 1:NumSessions

        RunIndices = (session-1)*2+(1:2);

        EmpiricalCovariates{session} = double(reshape( ...
            mean(FDAll(:,:,RunIndices),[1 3],'omitnan'), ...
            [],1));
    end



    %% 16.2. Construct empirical FC similarity kernels

    fprintf('\nConstructing empirical FC kernels:\n');

    MaskOff = triu(true(NumRegions),1);

    NumEdges = nnz(MaskOff);

    EmpiricalKernels = cell(NumSessions,1);

    KernelSymmetryErrors = zeros(NumSessions,1);

    KernelDiagonalErrors = zeros(NumSessions,1);

    KernelMinEigenvalues = zeros(NumSessions,1);

    for session = 1:NumSessions

        KernelTimer = tic;

        VariableName = ['X_',SessionNames{session}];

        RunIndices = (session-1)*2+(1:2);

        FCFeatures = zeros(NumSubjects,NumEdges,'single');

        for s = 1:NumSubjects

            X = Data.(VariableName){s};

            FD = reshape( ...
                FDAll(:,s,RunIndices),[],2);

            XClean = [];

            % Preserve the historical native-precision
            % concatenation and scrubbing convention.
            for run = 1:2

                Keep = isfinite(FD(:,run)) & ...
                    FD(:,run) < Threshold;

                XClean = [XClean;X{run}(Keep,:)];
            end

            % Compute full-spectrum regional FC directly
            % from the retained time courses.
            F = GSPTB_ComputeRegionalFeatures( ...
                double(XClean),{'fc'});

            FCFeatures(s,:) = single(F(MaskOff));
        end

        % Preserve the historical feature-to-kernel
        % precision convention.
        CurrentKernel = corr(double(FCFeatures)');

        assert(all(isfinite(CurrentKernel(:))), ...
            'Empirical FC kernel contains nonfinite values.');

        EmpiricalKernels{session} = CurrentKernel;

        % Record empirical kernel properties.
        KernelSymmetryErrors(session) = ...
            norm(CurrentKernel-CurrentKernel','fro') / ...
            norm(CurrentKernel,'fro');

        KernelDiagonalErrors(session) = ...
            max(abs(diag(CurrentKernel)-1));

        KernelMinEigenvalues(session) = min(eig( ...
            (CurrentKernel+CurrentKernel')/2));

        fprintf(['%s: %d participants, %d edges, ' ...
            '%.2f seconds\n'], ...
            SessionNames{session},NumSubjects, ...
            NumEdges,toc(KernelTimer));

        fprintf('  Symmetry error: %.9g\n', ...
            KernelSymmetryErrors(session));

        fprintf('  Unit diagonal error: %.9g\n', ...
            KernelDiagonalErrors(session));

        fprintf('  Minimum eigenvalue: %.9g\n', ...
            KernelMinEigenvalues(session));
    end

    % Release the large functional data arrays before
    % executing the prediction comparisons.
    clear Data FDAll FCFeatures X XClean F CurrentKernel;



    %% 16.3. Configure empirical prediction comparisons

    EmpiricalOpts.Lambda = Cfg.Prediction.Lambda;

    EmpiricalOpts.NumOuterSplits = NumOuterEmpirical;

    EmpiricalOpts.NumInnerFolds = NumInnerEmpirical;

    EmpiricalOpts.Splits = EmpiricalSplits;

    NumLambdaEmpirical = numel(EmpiricalOpts.Lambda);

    % Select three distributed outer splits and nine
    % distributed regularization values for independent
    % direct-solve validation.
    SelectedOuter = unique(round(linspace( ...
        1,NumOuterEmpirical,3)));

    SelectedLambda = unique(round(linspace( ...
        1,NumLambdaEmpirical,9)));

    ReducedLambda = EmpiricalOpts.Lambda(SelectedLambda);

    if RunFullEmpirical

        EvaluatedOuter = 1:NumOuterEmpirical;

    else

        EvaluatedOuter = SelectedOuter;
    end

    EmpiricalResults = cell(NumSessions,1);

    EmpiricalPredictions = cell(NumSessions,1);

    EmpiricalHistoricalError = 0;

    EmpiricalDirectError = 0;

    EmpiricalDirectPredictionError = 0;

    EmpiricalHistoricalComparisons = 0;

    EmpiricalDirectComparisons = 0;



    %% 16.4. Reduced independent empirical comparisons

    if RunEmpiricalDirect

        fprintf('\nIndependent empirical direct solves:\n');

        for session = 1:NumSessions

            ReducedOpts = EmpiricalOpts;

            ReducedOpts.Lambda = ReducedLambda;

            ReducedOpts.Covariate = ...
                EmpiricalCovariates{session};

            CurrentKernel = EmpiricalKernels{session};

            for no = SelectedOuter

                ComparisonTimer = tic;

                [Current,CurrentPredictions] = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
                    CurrentKernel,BEmpirical,ReducedOpts,no);

                [Expected,ExpectedPredictions] = ...
                    DirectNestedKRR(CurrentKernel, ...
                    BEmpirical,ReducedOpts,no);

                Error = CompareResults( ...
                    Current,Expected,EmpiricalTol);

                EmpiricalDirectError = max( ...
                    EmpiricalDirectError,Error);

                Error = ComparePredictions( ...
                    CurrentPredictions,ExpectedPredictions, ...
                    EmpiricalTol);

                EmpiricalDirectPredictionError = max( ...
                    EmpiricalDirectPredictionError,Error);

                EmpiricalDirectComparisons = ...
                    EmpiricalDirectComparisons+NumTargets;

                fprintf('%s, outer split %d: %.2f seconds\n', ...
                    SessionNames{session},no, ...
                    toc(ComparisonTimer));
            end
        end

    else

        fprintf('\nIndependent empirical direct solves skipped.\n');
    end



    %% 16.5. Historical empirical comparisons

    fprintf('\nHistorical empirical comparisons:\n');

    for session = 1:NumSessions

        SessionTimer = tic;

        CurrentOpts = EmpiricalOpts;

        CurrentOpts.Covariate = ...
            EmpiricalCovariates{session};

        CurrentKernel = EmpiricalKernels{session};

        if RunFullEmpirical

            [Current,CurrentPredictions] = ...
                GSPTB_KernelRidgeRegression_MultiTarget( ...
                CurrentKernel,BEmpirical,CurrentOpts);

            fprintf('%s revised implementation: %.2f seconds\n', ...
                SessionNames{session},toc(SessionTimer));

            ReferenceTimer = tic;

            Expected = ...
                GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                CurrentKernel,BEmpirical,CurrentOpts);

            fprintf('%s original implementation: %.2f seconds\n', ...
                SessionNames{session},toc(ReferenceTimer));

            Error = CompareResults(Current,Expected,0);

            EmpiricalHistoricalError = max( ...
                EmpiricalHistoricalError,Error);

            EmpiricalHistoricalComparisons = ...
                EmpiricalHistoricalComparisons+ ...
                NumOuterEmpirical*NumTargets;

        else

            % Retain the full output dimensions when
            % evaluating a subset of outer splits.
            Current.R2 = nan(NumOuterEmpirical,NumTargets);

            Current.R2_Cova = ...
                nan(NumOuterEmpirical,NumTargets);

            Current.LambdaOpt = ...
                nan(NumOuterEmpirical,NumTargets);

            CurrentPredictions = cell(NumOuterEmpirical,1);

            for no = EvaluatedOuter

                [Restricted,RestrictedPredictions] = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
                    CurrentKernel,BEmpirical,CurrentOpts,no);

                Expected = ...
                    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                    CurrentKernel,BEmpirical,CurrentOpts,no);

                Error = CompareResults(Restricted,Expected,0);

                EmpiricalHistoricalError = max( ...
                    EmpiricalHistoricalError,Error);

                Current.R2(no,:) = Restricted.R2(no,:);

                Current.R2_Cova(no,:) = ...
                    Restricted.R2_Cova(no,:);

                Current.LambdaOpt(no,:) = ...
                    Restricted.LambdaOpt(no,:);

                CurrentPredictions{no} = ...
                    RestrictedPredictions{no};

                EmpiricalHistoricalComparisons = ...
                    EmpiricalHistoricalComparisons+NumTargets;
            end
        end

        EmpiricalResults{session} = Current;

        EmpiricalPredictions{session} = CurrentPredictions;

        fprintf('%s completed: %.2f seconds\n', ...
            SessionNames{session},toc(SessionTimer));
    end



    %% 16.6. Empirical reproducibility summary

    fprintf('\nEmpirical reproducibility summary:\n');

    fprintf('Participants: %d\n',NumSubjects);

    fprintf('Regions: %d\n',NumRegions);

    fprintf('FC features: %d\n',NumEdges);

    fprintf('Behavioral targets: %d\n',NumTargets);

    fprintf('Sessions: %d\n',NumSessions);

    fprintf('Evaluated outer splits per session: %d\n', ...
        numel(EvaluatedOuter));

    fprintf('Inner folds: %d\n',NumInnerEmpirical);

    fprintf('Historical regularization values: %d\n', ...
        NumLambdaEmpirical);

    fprintf('Historical target configurations: %d\n', ...
        EmpiricalHistoricalComparisons);

    fprintf('Exact historical scalar comparisons: %d\n', ...
        3*EmpiricalHistoricalComparisons);

    fprintf('Historical maximum error: %.9g\n', ...
        EmpiricalHistoricalError);

    if RunEmpiricalDirect

        fprintf('Direct-solve regularization values: %d\n', ...
            numel(ReducedLambda));

        fprintf('Direct-solve target configurations: %d\n', ...
            EmpiricalDirectComparisons);

        fprintf('Direct-solve metric maximum error: %.9g\n', ...
            EmpiricalDirectError);

        fprintf('Direct-solve prediction maximum error: %.9g\n', ...
            EmpiricalDirectPredictionError);
    end

    TestsPassed = TestsPassed+1;

    fprintf('Test 14: Empirical reproducibility -- PASS\n');



    %% 17. Test 15: Empirical covariate sensitivity


    %% 17.1. Evaluate identical held-out predictions

    MetricNames = { ...
        'Unadjusted', ...
        'Historical', ...
        'WithIntercept', ...
        'CenteredFD'};

    NumMetrics = numel(MetricNames);

    NumEvaluated = numel(EvaluatedOuter);

    Metrics = nan(NumEvaluated,NumTargets, ...
        NumSessions,NumMetrics);

    MeanPredictionBias = nan( ...
        NumEvaluated,NumTargets,NumSessions);

    CenteredIdentityError = 0;

    CenteredOrderingViolations = 0;

    HistoricalMetricError = 0;

    for session = 1:NumSessions

        Current = EmpiricalResults{session};

        CurrentPredictions = EmpiricalPredictions{session};

        for e = 1:NumEvaluated

            no = EvaluatedOuter(e);

            Indices = EmpiricalSplits.leftout{no};

            C = EmpiricalCovariates{session}(Indices);

            CCentered = C-mean(C);

            X = [ones(numel(Indices),1),C];

            for t = 1:NumTargets

                Actual = BEmpirical(Indices,t);

                Fit = CurrentPredictions{no}(:,t);

                % Unadjusted prediction accuracy.
                Metrics(e,t,session,1) = ...
                    GSPTB_ComputeR2(Fit,Actual);

                % Historical FD adjustment.
                Metrics(e,t,session,2) = ...
                    GSPTB_ComputeR2_Covariate( ...
                    Fit,Actual,C,false);

                % Intercept-inclusive FD adjustment.
                Metrics(e,t,session,3) = ...
                    GSPTB_ComputeR2_Covariate( ...
                    Fit,Actual,C,true);

                % FD adjustment preserving prediction
                % and observation means.
                Metrics(e,t,session,4) = ...
                    GSPTB_ComputeR2_Covariate( ...
                    Fit,Actual,CCentered,false);

                % Confirm that recomputation reproduces
                % the metrics returned by nested KRR.
                Errors = [ ...
                    abs(Metrics(e,t,session,1)- ...
                        Current.R2(no,t)), ...
                    abs(Metrics(e,t,session,2)- ...
                        Current.R2_Cova(no,t))];

                assert(all(Errors == 0), ...
                    'Recomputed historical metrics differ.');

                HistoricalMetricError = max( ...
                    HistoricalMetricError,max(Errors));

                % Independently verify the analytical
                % prediction-bias penalty identity.
                Residual = ResidualizeSVD(Actual,X);

                ResidualSS = sum(Residual.^2);

                Bias = mean(Fit)-mean(Actual);

                MeanPredictionBias(e,t,session) = Bias;

                Penalty = numel(Indices)*Bias^2/ResidualSS;

                Expected = Metrics(e,t,session,3)-Penalty;

                Error = abs( ...
                    Metrics(e,t,session,4)-Expected);

                assert(Error <= Tol, ...
                    'Centered-FD bias penalty identity failed.');

                CenteredIdentityError = max( ...
                    CenteredIdentityError,Error);

                % Centered-FD R2 cannot exceed the
                % intercept-inclusive R2 except through
                % floating-point rounding.
                if Metrics(e,t,session,4) > ...
                        Metrics(e,t,session,3)+Tol

                    CenteredOrderingViolations = ...
                        CenteredOrderingViolations+1;
                end
            end
        end
    end

    assert(all(isfinite(Metrics(:))), ...
        'Nonfinite empirical sensitivity metrics.');

    assert(CenteredOrderingViolations == 0, ...
        'Centered-FD metric ordering was violated.');



    %% 17.2. Absolute empirical prediction performance

    fprintf('\nMean empirical prediction performance:\n');

    fprintf(['%-18s %-7s %12s %12s ' ...
        '%12s %12s\n'], ...
        'Target','Session','Raw','Historical', ...
        'Intercept','CenteredFD');

    for t = 1:NumTargets

        for session = 1:NumSessions

            Values = reshape( ...
                mean(Metrics(:,t,session,:),1),1,[]);

            fprintf(['%-18s %-7s %12.6f %12.6f ' ...
                '%12.6f %12.6f\n'], ...
                TargetNames{t},SessionNames{session}, ...
                Values);
        end
    end



    %% 17.3. Differences relative to historical adjustment

    DeltaIntercept = Metrics(:,:,:,3)-Metrics(:,:,:,2);

    DeltaCentered = Metrics(:,:,:,4)-Metrics(:,:,:,2);

    DeltaBias = Metrics(:,:,:,3)-Metrics(:,:,:,4);

    fprintf('\nIntercept-inclusive minus historical R2:\n');

    PrintTargetSessionSummary( ...
        DeltaIntercept,TargetNames,SessionNames);

    fprintf('\nCentered-FD minus historical R2:\n');

    PrintTargetSessionSummary( ...
        DeltaCentered,TargetNames,SessionNames);

    fprintf('\nIntercept-inclusive minus centered-FD R2:\n');

    PrintTargetSessionSummary( ...
        DeltaBias,TargetNames,SessionNames);



    %% 17.4. Mean prediction bias

    fprintf('\nMean prediction bias:\n');

    PrintTargetSessionSummary( ...
        MeanPredictionBias,TargetNames,SessionNames);



    %% 17.5. Analytical sensitivity summary

    fprintf('\nEmpirical analytical checks:\n');

    fprintf('Historical metric recomputation error: %.9g\n', ...
        HistoricalMetricError);

    fprintf('Centered-FD identity maximum error: %.9g\n', ...
        CenteredIdentityError);

    fprintf('Centered-FD ordering violations: %d\n', ...
        CenteredOrderingViolations);

    fprintf('Empirical validation time: %.2f seconds\n', ...
        toc(EmpiricalTimer));

    TestsPassed = TestsPassed+1;

    fprintf('Test 15: Empirical sensitivity -- PASS\n');

else

    NumTests = NumTests-2;

    fprintf('Test 14: Empirical reproducibility -- SKIPPED\n');

    fprintf('Test 15: Empirical sensitivity -- SKIPPED\n');
end



%% 18. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Synthetic historical maximum error: %.9g\n', ...
    HistoricalError);

fprintf('Synthetic direct-solve maximum error: %.9g\n', ...
    DirectError);

fprintf('Synthetic direct prediction maximum error: %.9g\n', ...
    DirectPredictionError);

fprintf('Target selection configurations: %d\n', ...
    TargetSelectionCount);

fprintf('Maximum regularization selection loss: %.9g\n', ...
    SelectionMaxLoss);

fprintf('Single-target maximum error: %.9g\n', ...
    SingleTargetError);

fprintf('Single-target prediction maximum error: %.9g\n', ...
    SingleTargetPredictionError);

fprintf('Outer splits with distinct target lambdas: %d/%d\n', ...
    sum(DistinctLambdaCount > 1),NumOuter);

fprintf('Restricted execution comparisons: %d\n', ...
    RestrictedComparisons);

fprintf('Independent outer metric comparisons: %d\n', ...
    OuterMetricComparisons);

fprintf('Independent outer metric maximum error: %.9g\n', ...
    OuterMetricError);

fprintf('Alternative covariate maximum effect: %.9g\n', ...
    CovariateEffect);

fprintf('Intercept metric maximum error: %.9g\n', ...
    InterceptMetricError);

fprintf('Kernel configurations: %d\n', ...
    KernelConfigurations);

fprintf('Kernel historical maximum error: %.9g\n', ...
    KernelHistoricalError);

fprintf('Kernel direct-solve maximum error: %.9g\n', ...
    KernelDirectError);

fprintf('Kernel prediction maximum error: %.9g\n', ...
    KernelPredictionError);

fprintf('Precision configurations: %d\n', ...
    PrecisionConfigurations);

fprintf('Precision maximum error: %.9g\n', ...
    PrecisionError);

fprintf('Invalid configurations rejected: %d\n', ...
    NumInvalid);

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



function Splits = CreateSyntheticSplits(S,NumOuter,NumInner)
% CreateSyntheticSplits - Generate predefined nested
% partitions for synthetic validation.
%
% Inputs:
%   S        - Number of synthetic participants.
%   NumOuter - Number of outer splits.
%   NumInner - Number of inner folds.
%
% Outputs:
%   Splits - Historical nested partition structure.
%
% Notes:
%   Synthetic participants are treated as independent.
%   Empirical validation uses the archived family-aware
%   prediction partitions instead.

    NumTest = round(0.2*S);

    Splits.leftout = cell(1,NumOuter);

    Splits.tt = cell(1,NumOuter);

    Splits.train = cell(1,NumOuter);

    Splits.test = cell(1,NumOuter);

    for no = 1:NumOuter

        Permutation = randperm(S);

        OuterTest = Permutation(1:NumTest);

        OuterTrain = Permutation(NumTest+1:end);

        Splits.leftout{no} = OuterTest;

        Splits.tt{no} = OuterTrain;

        Splits.train{no} = cell(1,NumInner);

        Splits.test{no} = cell(1,NumInner);

        % Assign each outer training participant to
        % exactly one inner validation fold.
        FoldID = mod(0:numel(OuterTrain)-1,NumInner)+1;

        for ni = 1:NumInner

            Splits.test{no}{ni} = ...
                OuterTrain(FoldID == ni);

            Splits.train{no}{ni} = ...
                OuterTrain(FoldID ~= ni);
        end
    end
end



function [Results,Predictions,InnerScores] = ...
    DirectNestedKRR(Ker,B,PredOpts,OuterIndex)
% DirectNestedKRR - Independent nested kernel ridge
% regression implementation using direct linear solves.
%
% Notes:
%   The historical model and evaluation conventions are
%   preserved, but inner predictions are computed
%   without eigendecomposition.
%
%   The regularized system is solved simultaneously
%   for all behavioral targets at each lambda.

    Ker = double(Ker);

    B = double(B);

    Lambda = double(PredOpts.Lambda(:)');

    NumOuter = PredOpts.NumOuterSplits;

    NumInner = PredOpts.NumInnerFolds;

    NumLambda = numel(Lambda);

    NumTargets = size(B,2);

    Splits = PredOpts.Splits;

    Results.R2 = nan(NumOuter,NumTargets);

    Results.R2_Cova = nan(NumOuter,NumTargets);

    Results.LambdaOpt = nan(NumOuter,NumTargets);

    Predictions = cell(NumOuter,1);

    InnerScores = cell(NumOuter,1);

    if nargin < 4 || isempty(OuterIndex)

        OuterIndices = 1:NumOuter;

    else

        OuterIndices = OuterIndex;
    end


    for no = OuterIndices

        Scores = nan(NumInner,NumLambda,NumTargets);

        % Independent inner model fitting.
        for ni = 1:NumInner

            Train = Splits.train{no}{ni};

            Test = Splits.test{no}{ni};

            KTrain = Ker(Train,Train);

            KTrain = (KTrain+KTrain')/2;

            KTest = Ker(Test,Train);

            Identity = eye(numel(Train));

            Actual = B(Test,:);

            for l = 1:NumLambda

                Alpha = (KTrain+Lambda(l)*Identity) ...
                    \ B(Train,:);

                Fit = KTest*Alpha;

                for t = 1:NumTargets

                    Scores(ni,l,t) = 1- ...
                        norm(Fit(:,t)-Actual(:,t))^2 / ...
                        norm(Actual(:,t)-mean(Actual(:,t)))^2;
                end
            end
        end

        InnerScores{no} = Scores;

        % Independently select regularization and
        % fit the outer models.
        Train = Splits.tt{no};

        Test = Splits.leftout{no};

        KTrain = Ker(Train,Train);

        KTest = Ker(Test,Train);

        Identity = eye(numel(Train));

        C = double(PredOpts.Covariate(Test,:));

        Predictions{no} = nan(numel(Test),NumTargets);

        for t = 1:NumTargets

            MeanScores = mean(Scores(:,:,t),1);

            [~,BestIndex] = max(MeanScores);

            BestLambda = Lambda(BestIndex);

            Results.LambdaOpt(no,t) = BestLambda;

            Alpha = (KTrain+BestLambda*Identity) ...
                \ B(Train,t);

            Fit = KTest*Alpha;

            Actual = B(Test,t);

            Predictions{no}(:,t) = Fit;

            % Independent unadjusted evaluation.
            Results.R2(no,t) = 1- ...
                norm(Fit-Actual)^2 / ...
                norm(Actual-mean(Actual))^2;

            % Independent covariate-adjusted evaluation.
            Residuals = ResidualizeSVD([Fit,Actual],C);

            Results.R2_Cova(no,t) = 1- ...
                norm(Residuals(:,1)-Residuals(:,2))^2 / ...
                norm(Residuals(:,2)-mean(Residuals(:,2)))^2;
        end
    end
end



function MaxError = CompareResults(A,B,Tol)
% CompareResults - Compare prediction result structures.
%
% Notes:
%   Regularization selections must match exactly.
%   A tolerance of zero requires exact metric agreement.
%   NaN locations must match for restricted execution.

    Fields = {'R2','R2_Cova','LambdaOpt'};

    MaxError = 0;

    for f = 1:numel(Fields)

        Field = Fields{f};

        X = A.(Field);

        Y = B.(Field);

        assert(isequal(size(X),size(Y)), ...
            'Result dimensions differ.');

        assert(isequal(isnan(X),isnan(Y)), ...
            'Result NaN locations differ.');

        if strcmp(Field,'LambdaOpt')

            assert(isequaln(X,Y), ...
                'Selected regularization values differ.');

        else

            Valid = ~isnan(X);

            assert(all(isfinite(X(Valid))) && ...
                all(isfinite(Y(Valid))), ...
                'Nonfinite comparison values.');

            Errors = abs(X(Valid)-Y(Valid));

            if isempty(Errors)

                continue;
            end

            assert(all(Errors <= Tol), ...
                'Prediction metrics differ beyond tolerance.');

            MaxError = max(MaxError,max(Errors));
        end
    end
end



function MaxError = ComparePredictions(A,B,Tol)
% ComparePredictions - Compare held-out prediction cells.
%
% Notes:
%   Prediction ordering and empty-cell locations must
%   match exactly. Numerical comparisons use the
%   supplied absolute tolerance.

    assert(isequal(size(A),size(B)), ...
        'Prediction cell dimensions differ.');

    MaxError = 0;

    for no = 1:numel(A)

        assert(isequal(size(A{no}),size(B{no})), ...
            'Prediction matrix dimensions differ.');

        if isempty(A{no})

            continue;
        end

        assert(all(isfinite(A{no}(:))) && ...
            all(isfinite(B{no}(:))), ...
            'Nonfinite held-out predictions.');

        Errors = abs(A{no}(:)-B{no}(:));

        assert(all(Errors <= Tol), ...
            'Held-out predictions differ beyond tolerance.');

        MaxError = max(MaxError,max(Errors));
    end
end



function Residuals = ResidualizeSVD(Y,X)
% ResidualizeSVD - Independently remove the component
% of Y lying in the column space of X.

    [U,S,~] = svd(X,'econ');

    SingularValues = diag(S);

    if isempty(SingularValues)

        Residuals = Y;

        return;
    end

    RankTolerance = max(size(X))* ...
        eps(max(SingularValues));

    RankX = sum(SingularValues > RankTolerance);

    if RankX == 0

        Residuals = Y;

        return;
    end

    Q = U(:,1:RankX);

    Residuals = Y-Q*(Q'*Y);
end



function PrintTargetSessionSummary( ...
    Values,TargetNames,SessionNames)
% PrintTargetSessionSummary - Report descriptive
% distributions for each behavioral target and session.
%
% Notes:
%   Values has dimensions outer split x target x session.
%   No statistical independence across splits is assumed.

    fprintf(['%-18s %-7s %12s %12s %12s ' ...
        '%12s %12s\n'], ...
        'Target','Session','Mean','Median','Q25','Q75', ...
        'MaxAbs');

    for t = 1:numel(TargetNames)

        for session = 1:numel(SessionNames)

            Current = Values(:,t,session);

            Current = Current(:);

            Quartiles = prctile(Current,[25,50,75]);

            fprintf(['%-18s %-7s %12.6f %12.6f ' ...
                '%12.6f %12.6f %12.6f\n'], ...
                TargetNames{t},SessionNames{session}, ...
                mean(Current),Quartiles(2), ...
                Quartiles(1),Quartiles(3), ...
                max(abs(Current)));
        end
    end
end



function MustFail(Fun)
% MustFail - Verify rejection of an invalid function call.

    Failed = false;

    try

        Fun();

    catch

        Failed = true;
    end

    assert(Failed,'An invalid configuration was accepted.');
end