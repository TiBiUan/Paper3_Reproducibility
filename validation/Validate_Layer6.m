% Validate_Layer6
%
% Description:
%   Integration validation of the migrated Paper 3
%   Layer 6 production script.
%
%   Executes the actual migrated production script
%   on a reduced empirical cohort and compares its
%   intermediate and final results against an
%   independently implemented historical reference.
%
%   The historical reference retains the original
%   Layer 6A Fourier projection, spectral power
%   computation, smooth filter calibration, filtered
%   FC extraction and behavioral prediction.
%
%   Additional tests assess checkpoint recovery
%   and rejection of incompatible checkpoints.
%
% Notes:
%   - Uses 60 empirical participants.
%   - Uses five representative spectral cutoffs,
%     including the terminal full-spectrum cutoff.
%   - Uses identical family-aware prediction splits
%     in both computational workflows.
%   - Uses the original spectral filter and KRR
%     implementations in the historical reference.
%   - Both workflows use the consolidated input
%     archive and shared harmonic computation.
%   - Temporary output files are isolated from
%     production scientific results.
%   - Exact agreement is required for intermediate
%     numerical quantities and selected lambdas.
%   - A tolerance of 1e-12 is permitted for the
%     adjusted coefficients of determination.
%
% Dependencies:
%   Script_Layer6
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeSpectralFilter_Original
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_KernelRidgeRegression_MultiTarget_Original
%
% See also:
%   Validate_Layer7



%% 1. Validation initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RepositoryRoot = fileparts( ...
    fileparts(mfilename('fullpath')));

ScriptFile = fullfile( ...
    RepositoryRoot,'scripts','Script_Layer6.m');

assert(isfile(ScriptFile), ...
    'Could not locate Script_Layer6.m.');

assert(exist( ...
    'GSPTB_ComputeSpectralFilter_Original','file') == 2, ...
    'Historical spectral filter function is unavailable.');

assert(exist( ...
    'GSPTB_KernelRidgeRegression_MultiTarget_Original', ...
    'file') == 2, ...
    'Historical KRR function is unavailable.');

ValidationTimer = tic;

rng(42,'twister');

TestsPassed = 0;

NumTests = 12;

Tolerance = 1e-12;

% Isolate validation files from scientific results.
TemporaryDirectory = tempname;

mkdir(TemporaryDirectory);

Cleanup = onCleanup(@() ...
    RemoveTemporaryDirectory(TemporaryDirectory));

ProductionDirectory = fullfile( ...
    TemporaryDirectory,'Production');

ResumeDirectory = fullfile( ...
    TemporaryDirectory,'Resume');

InvalidDirectory = fullfile( ...
    TemporaryDirectory,'Invalid');

mkdir(ProductionDirectory);

mkdir(ResumeDirectory);

mkdir(InvalidDirectory);

ResultFilename = 'Paper3_Filter_Layer6A.mat';

TraceFilename = 'Layer6_ValidationTrace.mat';



%% 2. Reduced-cohort configuration


%% 2.1. Dataset and prediction settings

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

Cfg.Data.ToLoad = round(linspace(1,875,60));

Cfg.Prediction.NumOuterSplits = 5;

Cfg.Prediction.NumInnerFolds = 3;

Cfg.Prediction.Lambda = logspace(-4,4,25);

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

Data = GSPTB_LoadPaper3Data(Cfg,Root);

Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,'NormalizedFiberDensity');

S = Data.NumSubjects;

R = Data.NumRegions;

Cfg.Filtering.KValues = [5,54,108,162,R];

KValues = Cfg.Filtering.KValues;

NumK = numel(KValues);

NumOuter = Cfg.Prediction.NumOuterSplits;

NumInner = Cfg.Prediction.NumInnerFolds;

NumFactors = numel(Cfg.Behavior.Names);

NumSessions = 2;

NumDirections = 2;

NumFilters = 4;

assert(S == 60);

assert(R == 216);

assert(NumK == 5);


%% 2.2. Family-aware reduced-cohort partitions

Splits = CreateReducedSplits( ...
    Data.FamilyKernel,NumOuter,NumInner);


%% 2.3. Validation summary

fprintf('\nLayer 6 integration validation\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: ');

fprintf('%d ',KValues);

fprintf('\n');

fprintf('Filter configurations: %d\n',NumFilters);

fprintf('Outer splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',NumInner);

fprintf('Regularization values: %d\n', ...
    numel(Cfg.Prediction.Lambda));



%% 3. Historical computational reference

fprintf('\nExecuting historical Layer 6A reference...\n');

HistoricalTimer = tic;

[HistoricalResults,HistoricalTrace,HistoricalPredOpts] = ...
    HistoricalLayer6(Cfg,Data,Adj,Splits);

HistoricalTime = toc(HistoricalTimer);

fprintf('Historical workflow completed: %.2f seconds\n', ...
    HistoricalTime);

% Release original input data before executing the
% migrated production script.
clear Data Adj;



%% 4. Execute the migrated production script

ExecutionOpts = struct();

ExecutionOpts.Root = Root;

ExecutionOpts.DataDirSave = ProductionDirectory;

ExecutionOpts.ValidationMode = true;

ExecutionOpts.Resume = false;

ExecutionOpts.ToLoad = Cfg.Data.ToLoad;

ExecutionOpts.KValues = KValues;

ExecutionOpts.NumOuterSplits = NumOuter;

ExecutionOpts.NumInnerFolds = NumInner;

ExecutionOpts.Lambda = Cfg.Prediction.Lambda;

ExecutionOpts.Splits = Splits;

fprintf('\nExecuting migrated Layer 6 script...\n');

ProductionTimer = tic;

RunProductionScript(ScriptFile,ExecutionOpts);

ProductionTime = toc(ProductionTimer);

fprintf('Migrated workflow completed: %.2f seconds\n', ...
    ProductionTime);

ResultFile = fullfile( ...
    ProductionDirectory,ResultFilename);

TraceFile = fullfile( ...
    ProductionDirectory,TraceFilename);

assert(isfile(ResultFile));

assert(isfile(TraceFile));

Migrated = load(ResultFile);

TraceData = load(TraceFile);

MigratedResults = Migrated.Results;

MigratedPredOpts = Migrated.PredOpts;

MigratedTrace = TraceData.ValidationTrace;

clear TraceData;



%% 5. Integration validation tests


%% 5.1. Test 1 - Initialization

CompareExact( ...
    HistoricalTrace.SubjectIndices, ...
    MigratedTrace.SubjectIndices, ...
    'Participant identifiers');

CompareExact( ...
    HistoricalTrace.RegionIndices, ...
    MigratedTrace.RegionIndices, ...
    'Region indices');

CompareExact( ...
    HistoricalTrace.B, ...
    MigratedTrace.B, ...
    'Behavioral targets');

CompareExact( ...
    HistoricalTrace.FamilyKernel, ...
    MigratedTrace.FamilyKernel, ...
    'Family kernel');

CompareExact( ...
    HistoricalTrace.Covariate_REST1, ...
    MigratedTrace.Covariate_REST1, ...
    'REST1 FD covariates');

CompareExact( ...
    HistoricalTrace.Covariate_REST2, ...
    MigratedTrace.Covariate_REST2, ...
    'REST2 FD covariates');

assert(isequaln( ...
    HistoricalTrace.Splits,MigratedTrace.Splits));

assert(isequaln( ...
    HistoricalPredOpts.Splits,MigratedPredOpts.Splits));

assert(isequaln( ...
    HistoricalPredOpts.Lambda,MigratedPredOpts.Lambda));

assert(HistoricalPredOpts.NumOuterSplits == ...
    MigratedPredOpts.NumOuterSplits);

assert(HistoricalPredOpts.NumInnerFolds == ...
    MigratedPredOpts.NumInnerFolds);

assert(HistoricalPredOpts.LeftOutFraction == ...
    MigratedPredOpts.LeftOutFraction);

assert(~MigratedPredOpts.IncludeIntercept);

fprintf('\nNative FD covariate precision:\n');

fprintf('REST1: %s\n', ...
    class(HistoricalPredOpts.Covariate_REST1));

fprintf('REST2: %s\n', ...
    class(HistoricalPredOpts.Covariate_REST2));

StructuralCount = 0;

StructuralMaxError = 0;

for s = 1:S

    Error = CompareExact( ...
        HistoricalTrace.Adj{s}, ...
        MigratedTrace.Adj{s}, ...
        'Structural connectivity');

    StructuralMaxError = max( ...
        StructuralMaxError,Error);

    StructuralCount = StructuralCount+1;
end

TestsPassed = TestsPassed+1;

fprintf('Test 1: Initialization -- PASS\n');


%% 5.2. Test 2 - Harmonics and eigenvalues

HarmonicCount = 0;

HarmonicMaxError = 0;

EigenvalueCount = 0;

EigenvalueMaxError = 0;

for s = 1:S

    Error = CompareExact( ...
        HistoricalTrace.U{s}, ...
        MigratedTrace.U{s}, ...
        'Individualized harmonics');

    HarmonicMaxError = max(HarmonicMaxError,Error);

    HarmonicCount = HarmonicCount+1;

    Error = CompareExact( ...
        HistoricalTrace.LambdaAll(:,s), ...
        MigratedTrace.LambdaAll(:,s), ...
        'Rayleigh quotient eigenvalues');

    EigenvalueMaxError = max(EigenvalueMaxError,Error);

    EigenvalueCount = EigenvalueCount+1;
end

assert(all(MigratedTrace.LambdaAll(:) >= 0));

TestsPassed = TestsPassed+1;

fprintf('Test 2: Harmonics and eigenvalues -- PASS\n');


%% 5.3. Test 3 - Fourier coefficient and PSD caches

FourierCount = 0;

FourierMaxError = 0;

PSDCount = 0;

PSDMaxError = 0;

for s = 1:S

    for session = 1:NumSessions

        Error = CompareExact( ...
            HistoricalTrace.XHatCache{s,session}, ...
            MigratedTrace.XHatCache{s,session}, ...
            'Fourier coefficient cache');

        FourierMaxError = max(FourierMaxError,Error);

        FourierCount = FourierCount+1;

        Error = CompareExact( ...
            HistoricalTrace.PSDCache(:,s,session), ...
            MigratedTrace.PSDCache(:,s,session), ...
            'Spectral power cache');

        PSDMaxError = max(PSDMaxError,Error);

        PSDCount = PSDCount+1;

        assert(isa( ...
            MigratedTrace.XHatCache{s,session},'single'));

        assert(isa( ...
            MigratedTrace.PSDCache(:,s,session),'single'));
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 3: Fourier and PSD caches -- PASS\n');


%% 5.4. Test 4 - Reference retained power

TargetPowerCount = 0;

TargetPowerMaxError = 0;

for k = 1:NumK

    K = KValues(k);

    Error = CompareExact( ...
        HistoricalTrace.TargetPower{k}, ...
        MigratedTrace.TargetPower{k}, ...
        'Reference retained power');

    TargetPowerMaxError = max( ...
        TargetPowerMaxError,Error);

    TargetPowerCount = TargetPowerCount+ ...
        numel(MigratedTrace.TargetPower{k});

    % Independently check the reference power
    % against explicit rectangular filter weights.
    LowWeights = zeros(R,1);

    HighWeights = zeros(R,1);

    LowWeights(1:K) = 1;

    HighWeights(R-K+1:R) = 1;

    for s = 1:S

        for session = 1:NumSessions

            PSD = double( ...
                MigratedTrace.PSDCache(:,s,session));

            ExpectedLow = ...
                sum(LowWeights.^2.*PSD)/sum(PSD);

            ExpectedHigh = ...
                sum(HighWeights.^2.*PSD)/sum(PSD);

            ActualLow = ...
                MigratedTrace.TargetPower{k}(s,session,1);

            ActualHigh = ...
                MigratedTrace.TargetPower{k}(s,session,2);

            assert(abs(ExpectedLow-ActualLow) <= Tolerance);

            assert(abs(ExpectedHigh-ActualHigh) <= Tolerance);
        end
    end
end

% Both rectangular reference filters retain the
% entire spectrum at the terminal cutoff.
assert(all( ...
    MigratedTrace.TargetPower{end}(:) == 1));

TestsPassed = TestsPassed+1;

fprintf('Test 4: Reference retained power -- PASS\n');


%% 5.5. Test 5 - Smooth spectral filter calibration

FilterCount = 0;

FilterMaxError = 0;

EffectiveKMaxError = 0;

RetainedPowerMaxError = 0;

IndexMatchingMaxError = 0;

PowerMatchingMaxError = 0;

FilterCounts = zeros(NumFilters,1);

FilterErrors = zeros(NumFilters,1);

for k = 1:NumK

    K = KValues(k);

    Error = CompareExact( ...
        HistoricalTrace.EffectiveK{k}, ...
        MigratedTrace.EffectiveK{k}, ...
        'Participant-level effective bandwidth');

    EffectiveKMaxError = max( ...
        EffectiveKMaxError,Error);

    Error = CompareExact( ...
        HistoricalTrace.RetainedPower{k}, ...
        MigratedTrace.RetainedPower{k}, ...
        'Participant-level retained power');

    RetainedPowerMaxError = max( ...
        RetainedPowerMaxError,Error);

    for s = 1:S

        for session = 1:NumSessions

            PSD = double( ...
                MigratedTrace.PSDCache(:,s,session));

            for f = 1:NumFilters

                for direction = 1:NumDirections

                    HistoricalH = ...
                        HistoricalTrace.Filters{k}( ...
                        :,s,session,direction,f);

                    MigratedH = ...
                        MigratedTrace.Filters{k}( ...
                        :,s,session,direction,f);

                    Error = CompareExact( ...
                        HistoricalH,MigratedH, ...
                        'Smooth spectral filter weights');

                    FilterMaxError = max( ...
                        FilterMaxError,Error);

                    FilterCount = FilterCount+1;

                    FilterCounts(f) = FilterCounts(f)+1;

                    FilterErrors(f) = max( ...
                        FilterErrors(f),Error);

                    assert(all(isfinite(MigratedH)));

                    assert(all(MigratedH >= 0));

                    assert(all(MigratedH <= 1));

                    % Independently compute the
                    % achieved effective bandwidth
                    % and retained spectral power.
                    ExpectedK = sum(MigratedH.^2);

                    ExpectedPower = ...
                        sum(MigratedH.^2.*PSD)/sum(PSD);

                    ActualK = ...
                        MigratedTrace.EffectiveK{k}( ...
                        s,session,direction,f);

                    ActualPower = ...
                        MigratedTrace.RetainedPower{k}( ...
                        s,session,direction,f);

                    assert(abs(ExpectedK-ActualK) ...
                        <= Tolerance);

                    assert(abs(ExpectedPower-ActualPower) ...
                        <= Tolerance);

                    % Evaluate the accuracy of the
                    % requested calibration criterion.
                    if mod(f,2) == 1

                        MatchingError = abs(ActualK-K);

                        IndexMatchingMaxError = max( ...
                            IndexMatchingMaxError, ...
                            MatchingError);

                    else

                        TargetPower = ...
                            MigratedTrace.TargetPower{k}( ...
                            s,session,direction);

                        MatchingError = ...
                            abs(ActualPower-TargetPower);

                        PowerMatchingMaxError = max( ...
                            PowerMatchingMaxError, ...
                            MatchingError);
                    end

                    % The historical root-finding
                    % procedure uses a boundary
                    % tolerance of 1e-10.
                    assert(MatchingError <= 1e-8, ...
                        'Unexpected filter matching error.');

                    % At the terminal cutoff all
                    % smooth filters are identity
                    % responses.
                    if K == R

                        assert(all(MigratedH == 1));
                    end
                end
            end
        end
    end
end

assert(FilterCount == ...
    S*NumK*NumSessions*NumDirections*NumFilters);

TestsPassed = TestsPassed+1;

fprintf('Test 5: Smooth filter calibration -- PASS\n');


%% 5.6. Test 6 - Filtered regional signals

ReconstructionCount = 0;

ReconstructionMaxError = 0;

for k = 1:NumK

    for s = 1:S

        HistoricalU = double(HistoricalTrace.U{s});

        MigratedU = double(MigratedTrace.U{s});

        for session = 1:NumSessions

            HistoricalXHat = double( ...
                HistoricalTrace.XHatCache{s,session});

            MigratedXHat = double( ...
                MigratedTrace.XHatCache{s,session});

            for f = 1:NumFilters

                for direction = 1:NumDirections

                    HistoricalH = ...
                        HistoricalTrace.Filters{k}( ...
                        :,s,session,direction,f);

                    MigratedH = ...
                        MigratedTrace.Filters{k}( ...
                        :,s,session,direction,f);

                    % Historical inline expression.
                    HistoricalX = ...
                        (HistoricalXHat.*HistoricalH')* ...
                        HistoricalU';

                    % Revised reconstruction function.
                    MigratedX = ...
                        GSPTB_ReconstructFilteredSignal( ...
                        MigratedU,MigratedXHat,MigratedH);

                    Error = CompareExact( ...
                        HistoricalX,MigratedX, ...
                        'Filtered regional signals');

                    ReconstructionMaxError = max( ...
                        ReconstructionMaxError,Error);

                    ReconstructionCount = ...
                        ReconstructionCount+1;
                end
            end
        end
    end
end

assert(ReconstructionCount == FilterCount);

TestsPassed = TestsPassed+1;

fprintf('Test 6: Filtered regional signals -- PASS\n');


%% 5.7. Test 7 - Filtered FC features

FeatureCount = 0;

FeatureMaxError = 0;

FeatureCounts = zeros(NumFilters,1);

FeatureErrors = zeros(NumFilters,1);

NumEdges = R*(R-1)/2;

for k = 1:NumK

    for session = 1:NumSessions

        for f = 1:NumFilters

            for direction = 1:NumDirections

                HistoricalFC = ...
                    HistoricalTrace.Features{k}{ ...
                    session,direction,f};

                MigratedFC = ...
                    MigratedTrace.Features{k}{ ...
                    session,direction,f};

                assert(isequal( ...
                    size(MigratedFC),[S,NumEdges]));

                assert(isa(MigratedFC,'single'));

                assert(all(isfinite(MigratedFC(:))));

                Error = CompareExact( ...
                    HistoricalFC,MigratedFC, ...
                    'Filtered FC features');

                FeatureMaxError = max( ...
                    FeatureMaxError,Error);

                FeatureCount = FeatureCount+1;

                FeatureCounts(f) = FeatureCounts(f)+1;

                FeatureErrors(f) = max( ...
                    FeatureErrors(f),Error);
            end
        end
    end
end

assert(FeatureCount == ...
    NumK*NumSessions*NumDirections*NumFilters);

TestsPassed = TestsPassed+1;

fprintf('Test 7: Filtered FC features -- PASS\n');


%% 5.8. Test 8 - Subject similarity kernels

KernelCount = 0;

KernelMaxError = 0;

SymmetryMaxError = 0;

DiagonalMaxError = 0;

MinimumEigenvalue = Inf;

for k = 1:NumK

    for session = 1:NumSessions

        for f = 1:NumFilters

            for direction = 1:NumDirections

                HistoricalKer = ...
                    HistoricalTrace.Kernels{ ...
                    k,session,direction,f};

                MigratedKer = ...
                    MigratedTrace.Kernels{ ...
                    k,session,direction,f};

                assert(isequal(size(MigratedKer),[S,S]));

                assert(all(isfinite(MigratedKer(:))));

                Error = CompareExact( ...
                    HistoricalKer,MigratedKer, ...
                    'Subject similarity kernels');

                KernelMaxError = max(KernelMaxError,Error);

                KernelCount = KernelCount+1;

                % Additional numerical diagnostics.
                SymmetryError = max(abs( ...
                    MigratedKer-MigratedKer'),[],'all');

                DiagonalError = max(abs( ...
                    diag(MigratedKer)-1));

                SymmetryMaxError = max( ...
                    SymmetryMaxError,SymmetryError);

                DiagonalMaxError = max( ...
                    DiagonalMaxError,DiagonalError);

                Eigenvalues = eig( ...
                    (MigratedKer+MigratedKer')/2);

                MinimumEigenvalue = min( ...
                    MinimumEigenvalue,min(Eigenvalues));

                assert(SymmetryError <= Tolerance);

                assert(DiagonalError <= Tolerance);

                assert(min(Eigenvalues) >= -1e-10);
            end
        end
    end
end

assert(KernelCount == FeatureCount);

TestsPassed = TestsPassed+1;

fprintf('Test 8: Subject similarity kernels -- PASS\n');


%% 5.9. Test 9 - Behavioral prediction and calibration

PredictionFields = {'R2','R2_Cova','LambdaOpt'};

PredictionCounts = zeros(3,1);

PredictionExactCounts = zeros(3,1);

PredictionMaxErrors = zeros(3,1);

ExpectedPredictionCount = ...
    KernelCount*NumOuter*NumFactors;

for m = 1:numel(PredictionFields)

    Field = PredictionFields{m};

    HistoricalValue = HistoricalResults.(Field);

    MigratedValue = MigratedResults.(Field);

    assert(isequal( ...
        size(HistoricalValue),size(MigratedValue)));

    assert(strcmp( ...
        class(HistoricalValue),class(MigratedValue)));

    % No invalid prediction configurations are
    % expected for Layer 6.
    assert(all(isfinite(HistoricalValue(:))));

    assert(all(isfinite(MigratedValue(:))));

    Difference = abs(HistoricalValue-MigratedValue);

    PredictionCounts(m) = numel(Difference);

    PredictionExactCounts(m) = nnz(Difference == 0);

    PredictionMaxErrors(m) = max(Difference(:));

    assert(PredictionCounts(m) == ...
        ExpectedPredictionCount);

    if strcmp(Field,'R2_Cova')

        assert(PredictionMaxErrors(m) <= Tolerance);

    else

        assert(PredictionMaxErrors(m) == 0);
    end

    fprintf(['Prediction comparison: %s, ' ...
        'exact=%d/%d, maximum error=%.9g\n'], ...
        Field,PredictionExactCounts(m), ...
        PredictionCounts(m),PredictionMaxErrors(m));
end

% Compare the scientific calibration summaries.
MeanEffectiveKMaxError = CompareExact( ...
    HistoricalResults.EffectiveK, ...
    MigratedResults.EffectiveK, ...
    'Mean effective bandwidth');

MeanRetainedPowerMaxError = CompareExact( ...
    HistoricalResults.RetainedPower, ...
    MigratedResults.RetainedPower, ...
    'Mean retained power');

% Independently check the participant aggregation.
for k = 1:NumK

    for session = 1:NumSessions

        for f = 1:NumFilters

            for direction = 1:NumDirections

                ExpectedK = mean( ...
                    MigratedTrace.EffectiveK{k}( ...
                    :,session,direction,f));

                ExpectedPower = mean( ...
                    MigratedTrace.RetainedPower{k}( ...
                    :,session,direction,f));

                assert(ExpectedK == ...
                    MigratedResults.EffectiveK( ...
                    k,session,direction,f));

                assert(ExpectedPower == ...
                    MigratedResults.RetainedPower( ...
                    k,session,direction,f));
            end
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf(['Test 9: Behavioral prediction and ' ...
    'calibration -- PASS\n']);


%% 5.10. Test 10 - Metadata and MAT-file storage

MetadataFields = { ...
    'Layer', ...
    'Description', ...
    'KValues', ...
    'FactorNames', ...
    'SubjectIndices', ...
    'FilterMethods', ...
    'FilterCriteria', ...
    'FilterLabels'};

for m = 1:numel(MetadataFields)

    Field = MetadataFields{m};

    assert(isequaln( ...
        HistoricalResults.(Field), ...
        MigratedResults.(Field)), ...
        'Metadata mismatch: %s.',Field);
end

ExpectedResultDimensions = [ ...
    NumK,NumOuter,NumFactors,NumSessions, ...
    NumDirections,NumFilters];

ExpectedCalibrationDimensions = [ ...
    NumK,NumSessions,NumDirections,NumFilters];

for m = 1:numel(PredictionFields)

    assert(isequal( ...
        size(MigratedResults.(PredictionFields{m})), ...
        ExpectedResultDimensions));
end

assert(isequal( ...
    size(MigratedResults.EffectiveK), ...
    ExpectedCalibrationDimensions));

assert(isequal( ...
    size(MigratedResults.RetainedPower), ...
    ExpectedCalibrationDimensions));

assert(all(MigratedResults.Completed));

assert(islogical(MigratedResults.Completed));

assert(isequal( ...
    size(MigratedResults.Completed),[NumK,1]));

assert(isequal( ...
    size(MigratedResults.Runtime),[NumK,1]));

assert(all(isfinite(MigratedResults.Runtime)));

assert(all(MigratedResults.Runtime >= 0));

% Verify the saved MAT-file variable organization.
ResultVariables = whos('-file',ResultFile);

TraceVariables = whos('-file',TraceFile);

assert(isequal( ...
    sort({ResultVariables.name}), ...
    sort({'Results','PredOpts','Cfg'})));

assert(isequal( ...
    {TraceVariables.name},{'ValidationTrace'}));

assert(isequaln(Migrated.Cfg,Cfg));

assert(isequaln(MigratedPredOpts.Splits,Splits));

assert(~MigratedPredOpts.IncludeIntercept);

TestsPassed = TestsPassed+1;

fprintf('Test 10: Metadata and MAT-file storage -- PASS\n');



%% 6. Checkpoint recovery validation


%% 6.1. Test 11 - Recover an incomplete execution

fprintf('\nTesting checkpoint recovery...\n');

% Create a compatible checkpoint containing only
% the first three completed spectral cutoffs.
Checkpoint = Migrated;

NumCompleted = 3;

Remaining = NumCompleted+1:NumK;

Checkpoint.Results.Completed(Remaining) = false;

Checkpoint.Results.Runtime(Remaining) = NaN;

for m = 1:numel(PredictionFields)

    Field = PredictionFields{m};

    Checkpoint.Results.(Field)( ...
        Remaining,:,:,:,:,:) = NaN;
end

Checkpoint.Results.EffectiveK( ...
    Remaining,:,:,:) = NaN;

Checkpoint.Results.RetainedPower( ...
    Remaining,:,:,:) = NaN;

ResumeFile = fullfile( ...
    ResumeDirectory,ResultFilename);

save(ResumeFile,'-struct','Checkpoint','-v7.3');

ResumeOpts = ExecutionOpts;

ResumeOpts.DataDirSave = ResumeDirectory;

ResumeOpts.Resume = true;

ResumeTimer = tic;

RunProductionScript(ScriptFile,ResumeOpts);

ResumeTime = toc(ResumeTimer);

Recovered = load(ResumeFile);

% All scientific outputs must agree with the
% uninterrupted migrated execution.
ScientificFields = { ...
    'R2','R2_Cova','LambdaOpt', ...
    'EffectiveK','RetainedPower'};

for m = 1:numel(ScientificFields)

    Field = ScientificFields{m};

    CompareExact( ...
        MigratedResults.(Field), ...
        Recovered.Results.(Field), ...
        ['Recovered ',Field]);
end

for m = 1:numel(MetadataFields)

    Field = MetadataFields{m};

    assert(isequaln( ...
        MigratedResults.(Field), ...
        Recovered.Results.(Field)));
end

assert(all(Recovered.Results.Completed));

assert(isequaln(Recovered.Cfg,Migrated.Cfg));

assert(isequaln(Recovered.PredOpts,Migrated.PredOpts));

% Previously completed cutoffs must not have been
% recomputed or assigned new execution times.
assert(isequaln( ...
    Recovered.Results.Runtime(1:NumCompleted), ...
    MigratedResults.Runtime(1:NumCompleted)));

assert(all(isfinite(Recovered.Results.Runtime)));

assert(all(Recovered.Results.Runtime >= 0));

% Validation traces should contain only the newly
% computed spectral cutoffs.
ResumeTraceFile = fullfile( ...
    ResumeDirectory,TraceFilename);

ResumeTraceData = load( ...
    ResumeTraceFile,'ValidationTrace');

ResumeTrace = ResumeTraceData.ValidationTrace;

assert(all(cellfun(@isempty, ...
    ResumeTrace.Filters(1:NumCompleted))));

assert(all(cellfun(@isempty, ...
    ResumeTrace.Features(1:NumCompleted))));

for k = Remaining

    CompareExact( ...
        MigratedTrace.Filters{k}, ...
        ResumeTrace.Filters{k}, ...
        'Recovered filter weights');

    CompareExact( ...
        MigratedTrace.EffectiveK{k}, ...
        ResumeTrace.EffectiveK{k}, ...
        'Recovered effective bandwidth');

    CompareExact( ...
        MigratedTrace.RetainedPower{k}, ...
        ResumeTrace.RetainedPower{k}, ...
        'Recovered retained power');

    for session = 1:NumSessions

        for direction = 1:NumDirections

            for f = 1:NumFilters

                CompareExact( ...
                    MigratedTrace.Features{k}{ ...
                    session,direction,f}, ...
                    ResumeTrace.Features{k}{ ...
                    session,direction,f}, ...
                    'Recovered FC features');

                CompareExact( ...
                    MigratedTrace.Kernels{ ...
                    k,session,direction,f}, ...
                    ResumeTrace.Kernels{ ...
                    k,session,direction,f}, ...
                    'Recovered subject kernel');
            end
        end
    end
end

% Check that rerunning an already completed
% checkpoint leaves the result file unchanged.
CompletedBefore = load(ResumeFile);

RunProductionScript(ScriptFile,ResumeOpts);

CompletedAfter = load(ResumeFile);

assert(isequaln(CompletedBefore,CompletedAfter));

TestsPassed = TestsPassed+1;

fprintf('Test 11: Checkpoint recovery -- PASS\n');

clear ResumeTrace ResumeTraceData;


%% 6.2. Test 12 - Reject incompatible checkpoints

fprintf('\nTesting incompatible checkpoints...\n');

InvalidOpts = ExecutionOpts;

InvalidOpts.DataDirSave = InvalidDirectory;

InvalidOpts.Resume = true;

InvalidFile = fullfile( ...
    InvalidDirectory,ResultFilename);

NumRejected = 0;

% Case 1: Incompatible analysis configuration.
Invalid = Checkpoint;

Invalid.Cfg.Data.ScrubbingThreshold = ...
    Invalid.Cfg.Data.ScrubbingThreshold/2;

save(InvalidFile,'-struct','Invalid','-v7.3');

AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint configuration differs.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

% Case 2: Incompatible regularization grid.
Invalid = Checkpoint;

Invalid.PredOpts.Lambda = ...
    Invalid.PredOpts.Lambda*2;

save(InvalidFile,'-struct','Invalid','-v7.3');

AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint prediction settings differ.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

% Case 3: Incompatible filter metadata.
Invalid = Checkpoint;

Invalid.Results.FilterLabels{1} = 'InvalidFilter';

save(InvalidFile,'-struct','Invalid','-v7.3');

AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: FilterLabels.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

% Case 4: Incompatible result dimensions.
Invalid = Checkpoint;

Invalid.Results.R2 = ...
    Invalid.Results.R2(1:end-1,:,:,:,:,:);

save(InvalidFile,'-struct','Invalid','-v7.3');

AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Unexpected checkpoint dimensions: R2.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

% Case 5: Noncontiguous completion sequence.
Invalid = Checkpoint;

Invalid.Results.Completed(2) = false;

save(InvalidFile,'-struct','Invalid','-v7.3');

AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint completion sequence is inconsistent.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

% Case 6: Existing output with resumption disabled.
Invalid = Checkpoint;

save(InvalidFile,'-struct','Invalid','-v7.3');

NoResumeOpts = InvalidOpts;

NoResumeOpts.Resume = false;

AssertRejected( ...
    ScriptFile,NoResumeOpts, ...
    'Output file already exists.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

assert(NumRejected == 6);

TestsPassed = TestsPassed+1;

fprintf('Test 12: Incompatible checkpoints -- PASS\n');



%% 7. Validation summary


%% 7.1. Intermediate numerical comparisons

fprintf('\nIntermediate result comparisons:\n');

fprintf('Structural matrices: %d\n',StructuralCount);

fprintf('Structural maximum error: %.9g\n', ...
    StructuralMaxError);

fprintf('Harmonic bases: %d\n',HarmonicCount);

fprintf('Harmonic maximum error: %.9g\n', ...
    HarmonicMaxError);

fprintf('Eigenvalue vectors: %d\n',EigenvalueCount);

fprintf('Eigenvalue maximum error: %.9g\n', ...
    EigenvalueMaxError);

fprintf('Fourier coefficient caches: %d\n',FourierCount);

fprintf('Fourier maximum error: %.9g\n', ...
    FourierMaxError);

fprintf('PSD vectors: %d\n',PSDCount);

fprintf('PSD maximum error: %.9g\n',PSDMaxError);

fprintf('Reference power values: %d\n',TargetPowerCount);

fprintf('Reference power maximum error: %.9g\n', ...
    TargetPowerMaxError);

fprintf('Spectral filters: %d\n',FilterCount);

fprintf('Filter maximum error: %.9g\n',FilterMaxError);

fprintf('Filtered regional signals: %d\n', ...
    ReconstructionCount);

fprintf('Reconstruction maximum error: %.9g\n', ...
    ReconstructionMaxError);


%% 7.2. Filter calibration comparisons

fprintf('\nFilter calibration comparisons:\n');

fprintf('%-24s %12s %14s\n', ...
    'Filter','Comparisons','MaxError');

for f = 1:NumFilters

    fprintf('%-24s %12d %14.9g\n', ...
        MigratedResults.FilterLabels{f}, ...
        FilterCounts(f),FilterErrors(f));
end

fprintf('Participant-level bandwidth comparisons: %d\n', ...
    FilterCount);

fprintf('Effective bandwidth maximum error: %.9g\n', ...
    EffectiveKMaxError);

fprintf('Participant-level power comparisons: %d\n', ...
    FilterCount);

fprintf('Retained power maximum error: %.9g\n', ...
    RetainedPowerMaxError);

fprintf('Maximum index matching error: %.9g\n', ...
    IndexMatchingMaxError);

fprintf('Maximum power matching error: %.9g\n', ...
    PowerMatchingMaxError);


%% 7.3. Filtered FC feature comparisons

fprintf('\nFiltered FC feature comparisons:\n');

fprintf('%-24s %12s %14s\n', ...
    'Filter','Comparisons','MaxError');

for f = 1:NumFilters

    fprintf('%-24s %12d %14.9g\n', ...
        MigratedResults.FilterLabels{f}, ...
        FeatureCounts(f),FeatureErrors(f));
end

fprintf('Total feature matrices: %d\n',FeatureCount);

fprintf('Feature maximum error: %.9g\n',FeatureMaxError);


%% 7.4. Kernel comparisons

fprintf('\nKernel comparisons:\n');

fprintf('Exact kernel matches: %d\n',KernelCount);

fprintf('Kernel maximum error: %.9g\n',KernelMaxError);

fprintf('Maximum symmetry error: %.9g\n', ...
    SymmetryMaxError);

fprintf('Maximum diagonal error: %.9g\n', ...
    DiagonalMaxError);

fprintf('Minimum kernel eigenvalue: %.9g\n', ...
    MinimumEigenvalue);


%% 7.5. Prediction and calibration summaries

fprintf('\nPrediction result comparisons:\n');

fprintf('%-14s %12s %12s %14s\n', ...
    'Field','Compared','Exact','MaxError');

for m = 1:numel(PredictionFields)

    fprintf('%-14s %12d %12d %14.9g\n', ...
        PredictionFields{m}, ...
        PredictionCounts(m), ...
        PredictionExactCounts(m), ...
        PredictionMaxErrors(m));
end

fprintf('Total scalar prediction comparisons: %d\n', ...
    sum(PredictionCounts));

fprintf('Total exact scalar comparisons: %d\n', ...
    sum(PredictionExactCounts));

fprintf('Mean effective bandwidth comparisons: %d\n', ...
    numel(MigratedResults.EffectiveK));

fprintf('Mean effective bandwidth maximum error: %.9g\n', ...
    MeanEffectiveKMaxError);

fprintf('Mean retained power comparisons: %d\n', ...
    numel(MigratedResults.RetainedPower));

fprintf('Mean retained power maximum error: %.9g\n', ...
    MeanRetainedPowerMaxError);

fprintf('Metadata fields compared: %d\n', ...
    numel(MetadataFields));


%% 7.6. Checkpoint recovery summary

fprintf('\nCheckpoint recovery summary:\n');

fprintf('Previously completed cutoffs: %d\n', ...
    NumCompleted);

fprintf('Recovered cutoffs: %d\n', ...
    numel(Remaining));

fprintf('Recovered scientific outputs: exact\n');

fprintf('Completed checkpoint unchanged: yes\n');

fprintf('Incompatible checkpoints rejected: %d/6\n', ...
    NumRejected);

fprintf('Checkpoint recovery time: %.2f seconds\n', ...
    ResumeTime);


%% 7.7. Global validation outcome

assert(TestsPassed == NumTests);

% Explicitly remove temporary validation files.
clear Cleanup;

assert(~isfolder(TemporaryDirectory), ...
    'Temporary validation directory was not removed.');

fprintf('\nGlobal integration validation summary:\n');

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Historical execution time: %.2f seconds\n', ...
    HistoricalTime);

fprintf('Migrated execution time: %.2f seconds\n', ...
    ProductionTime);

fprintf('Total validation time: %.2f seconds\n', ...
    toc(ValidationTimer));

fprintf('Temporary validation files removed: yes\n');

fprintf('\nLayer 6 integration validation completed.\n');



%% Local function - Execute production script

function RunProductionScript(ScriptFile,ExecutionOpts)

    % Execute the actual production script in an
    % isolated function workspace.
    run(ScriptFile);
end



%% Local function - Exact numerical comparison

function MaxError = CompareExact(A,B,Label)

    assert(isequal(size(A),size(B)), ...
        '%s: dimensions differ.',Label);

    assert(strcmp(class(A),class(B)), ...
        '%s: numerical classes differ.',Label);

    Finite = isfinite(A) & isfinite(B);

    if any(Finite(:))

        Difference = abs( ...
            double(A(Finite))-double(B(Finite)));

        MaxError = max(Difference(:));

    else

        MaxError = 0;
    end

    assert(isequaln(A,B), ...
        '%s: numerical mismatch (max error %.9g).', ...
        Label,MaxError);
end



%% Local function - Expected checkpoint rejection

function AssertRejected(ScriptFile,ExecutionOpts,Message)

    Rejected = false;

    try

        RunProductionScript(ScriptFile,ExecutionOpts);

    catch ME

        % Require the intended checkpoint rejection,
        % rather than accepting an unrelated error.
        assert(contains(ME.message,Message), ...
            'Unexpected error: %s',ME.message);

        Rejected = true;
    end

    assert(Rejected, ...
        'An incompatible checkpoint was accepted.');
end



%% Local function - Remove temporary validation files

function RemoveTemporaryDirectory(Directory)

    if isfolder(Directory)

        rmdir(Directory,'s');
    end
end



%% Local function - Reduced family-aware partitions

function Splits = CreateReducedSplits( ...
    FamilyKernel,NumOuter,NumInner)

    S = size(FamilyKernel,1);

    assert(isequal(size(FamilyKernel),[S,S]));

    assert(isequal(FamilyKernel,FamilyKernel'));

    assert(all(diag(FamilyKernel) == 1));

    % Identify connected family components.
    FamilyGraph = graph(logical(FamilyKernel-eye(S)));

    FamilyID = conncomp(FamilyGraph);

    Families = unique(FamilyID);

    NumFamilies = numel(Families);

    Members = cell(NumFamilies,1);

    for f = 1:NumFamilies

        Members{f} = find(FamilyID == Families(f));
    end

    fprintf('Reduced-cohort family components: %d\n', ...
        NumFamilies);

    Splits = struct();

    Splits.leftout = cell(1,NumOuter);

    Splits.tt = cell(1,NumOuter);

    Splits.test = cell(1,NumOuter);

    Splits.train = cell(1,NumOuter);

    TargetTestSize = round(0.2*S);

    for no = 1:NumOuter

        FamilyOrder = randperm(NumFamilies);

        TestFamilies = [];

        TestSubjects = [];

        % Assign complete family components to
        % the outer test set.
        for f = FamilyOrder

            TestFamilies = [TestFamilies,f];

            TestSubjects = [TestSubjects,Members{f}];


            if numel(TestSubjects) >= TargetTestSize

                break;
            end
        end

        TestSubjects = sort(TestSubjects);

        TrainSubjects = setdiff(1:S,TestSubjects);

        Splits.leftout{no} = TestSubjects;

        Splits.tt{no} = TrainSubjects;

        assert(isempty(intersect( ...
            TrainSubjects,TestSubjects)));

        assert(isequal( ...
            sort([TrainSubjects,TestSubjects]),1:S));

        assert(~any(FamilyKernel( ...
            TrainSubjects,TestSubjects),'all'));

        % Assign remaining family components to
        % balanced inner validation folds.
        TrainFamilies = setdiff( ...
            FamilyOrder,TestFamilies,'stable');

        FoldMembers = cell(1,NumInner);

        FoldSizes = zeros(1,NumInner);

        for f = TrainFamilies

            [~,Fold] = min(FoldSizes);


            FoldMembers{Fold} = [ ...
                FoldMembers{Fold},Members{f}];


            FoldSizes(Fold) = numel(FoldMembers{Fold});
        end

        Splits.test{no} = cell(1,NumInner);

        Splits.train{no} = cell(1,NumInner);

        AllValidationSubjects = [];

        for ni = 1:NumInner

            ValidationSubjects = sort(FoldMembers{ni});

            InnerTrainSubjects = setdiff( ...
                TrainSubjects,ValidationSubjects);

            Splits.test{no}{ni} = ValidationSubjects;

            Splits.train{no}{ni} = InnerTrainSubjects;

            assert(~isempty(ValidationSubjects));

            assert(~isempty(InnerTrainSubjects));

            assert(isempty(intersect( ...
                ValidationSubjects,InnerTrainSubjects)));

            assert(isequal( ...
                sort([ValidationSubjects, ...
                InnerTrainSubjects]),TrainSubjects));

            assert(~any(FamilyKernel( ...
                ValidationSubjects, ...
                InnerTrainSubjects),'all'));

            assert(isempty(intersect( ...
                ValidationSubjects,TestSubjects)));

            assert(isempty(intersect( ...
                InnerTrainSubjects,TestSubjects)));

            AllValidationSubjects = [ ...
                AllValidationSubjects,ValidationSubjects];
        end

        assert(isequal( ...
            sort(AllValidationSubjects),TrainSubjects));

        fprintf(['Outer %d: train=%d, test=%d, ' ...
            'inner validation sizes='], ...
            no,numel(TrainSubjects),numel(TestSubjects));

        fprintf('%d ',FoldSizes);

        fprintf('\n');
    end
end



%% Local function - Historical Layer 6A reference

function [Results,Trace,PredOpts] = ...
    HistoricalLayer6(Cfg,Data,Adj,Splits)

    % Independently implement the original Layer 6A
    % computational expressions using the consolidated
    % input archive and reduced validation settings.



    %% 1. Historical initialization

    S = Data.NumSubjects;

    R = Data.NumRegions;

    KValues = Cfg.Filtering.KValues;

    NumK = numel(KValues);

    PredOpts = struct();

    PredOpts.NumOuterSplits = ...
        Cfg.Prediction.NumOuterSplits;

    PredOpts.NumInnerFolds = ...
        Cfg.Prediction.NumInnerFolds;

    PredOpts.LeftOutFraction = ...
        Cfg.Prediction.LeftOutFraction;

    PredOpts.Lambda = Cfg.Prediction.Lambda;

    PredOpts.FamilyKernel = Data.FamilyKernel;

    FDAll = Data.FramewiseDisplacement;

    PredOpts.Covariate_REST1 = reshape( ...
        mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

    PredOpts.Covariate_REST2 = reshape( ...
        mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);

    PredOpts.Splits = Splits;

    NumOuter = PredOpts.NumOuterSplits;

    B = [Data.FactorScores.MentalHealth, ...
         Data.FactorScores.Cognition, ...
         Data.FactorScores.ProcessingSpeed, ...
         Data.FactorScores.SubstanceUse];

    FactorNames = {'MentalHealth','Cognition', ...
        'ProcessingSpeed','SubstanceUse'};

    NumFactors = size(B,2);

    Mask = triu(true(R),1);

    NumEdges = nnz(Mask);

    FilterMethods = { ...
        'heat','heat','regularized','regularized'};

    FilterCriteria = { ...
        'indices','power','indices','power'};

    FilterLabels = { ...
        'Heat_Indices','Heat_Power', ...
        'Regularized_Indices','Regularized_Power'};

    NumFilters = numel(FilterLabels);

    Trace = struct();

    Trace.SubjectIndices = Data.SubjectIndices;

    Trace.RegionIndices = Data.RegionIndices;

    Trace.B = B;

    Trace.FamilyKernel = Data.FamilyKernel;

    Trace.Covariate_REST1 = PredOpts.Covariate_REST1;

    Trace.Covariate_REST2 = PredOpts.Covariate_REST2;

    Trace.Splits = Splits;

    Trace.Adj = Adj;



    %% 2. Historical harmonics and eigenvalues

    LambdaAll = zeros(R,S);

    Data.U = cell(S,1);

    for s = 1:S

        A = double(Adj{s});

        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,'normalized',0);

        Data.U{s} = GSPTB_ComputeSortedHarmonics( ...
            G,Info.Order);

        U = Data.U{s};

        Lambda = real(sum(U.*(G*U),1))';

        Residual = norm(G*U-U.*Lambda','fro') / ...
            max(1,norm(G,'fro'));

        assert(Residual < 1e-6);

        assert(all(diff(Lambda) >= -1e-8));

        assert(min(Lambda) > -1e-8);

        LambdaAll(:,s) = max(Lambda,0);
    end

    Trace.U = Data.U;

    Trace.LambdaAll = LambdaAll;



    %% 3. Historical Fourier projection and PSD

    XHatCache = cell(S,2);

    PSDCache = zeros(R,S,2,'single');

    for s = 1:S

        U = double(Data.U{s});

        for session = 1:2

            if session == 1

                X = Data.X_REST1{s};

            else

                X = Data.X_REST2{s};
            end

            FD = Data.FramewiseDisplacement(:,s, ...
                (session-1)*2+(1:2));

            XClean = [];

            for run = 1:2

                assert(size(X{run},2) == R);

                assert(size(X{run},1) == size(FD,1));

                Keep = isfinite(FD(:,run)) & ...
                    FD(:,run) < Cfg.Data.ScrubbingThreshold;

                XClean = [XClean;X{run}(Keep,:)];
            end

            assert(size(XClean,1) >= 3);

            XHat = double(XClean)*U;

            XHatCentered = XHat-mean(XHat,1);

            PSD = sum(XHatCentered.^2,1)';

            assert(all(isfinite(PSD)) && ...
                all(PSD >= 0) && sum(PSD) > 0);

            XHatCache{s,session} = single(XHat);

            PSDCache(:,s,session) = single(PSD);
        end
    end

    Trace.XHatCache = XHatCache;

    Trace.PSDCache = PSDCache;



    %% 4. Historical result initialization

    Results = struct();

    Results.Layer = '6A';

    Results.Description = ...
        'Spectral filter shape and bandwidth matching';

    Results.KValues = KValues;

    Results.FactorNames = FactorNames;

    Results.SubjectIndices = Data.SubjectIndices;

    Results.FilterMethods = FilterMethods;

    Results.FilterCriteria = FilterCriteria;

    Results.FilterLabels = FilterLabels;

    Results.R2 = NaN( ...
        NumK,NumOuter,NumFactors,2,2,NumFilters);

    Results.R2_Cova = NaN( ...
        NumK,NumOuter,NumFactors,2,2,NumFilters);

    Results.LambdaOpt = NaN( ...
        NumK,NumOuter,NumFactors,2,2,NumFilters);

    Results.EffectiveK = NaN(NumK,2,2,NumFilters);

    Results.RetainedPower = NaN(NumK,2,2,NumFilters);

    Results.Runtime = NaN(NumK,1);

    Results.Completed = false(NumK,1);

    Trace.Filters = cell(NumK,1);

    Trace.Features = cell(NumK,1);

    Trace.Kernels = cell(NumK,2,2,NumFilters);

    Trace.EffectiveK = cell(NumK,1);

    Trace.RetainedPower = cell(NumK,1);

    Trace.TargetPower = cell(NumK,1);



    %% 5. Historical filtering and prediction

    for k = 1:NumK

        K = KValues(k);

        CutoffTimer = tic;


        %% 5.1. Feature allocation

        FC = cell(2,2,NumFilters);

        for f = 1:NumFilters

            for session = 1:2

                for direction = 1:2

                    FC{session,direction,f} = ...
                        zeros(S,NumEdges,'single');
                end
            end
        end

        EffectiveK = zeros(S,2,2,NumFilters);

        RetainedPower = zeros(S,2,2,NumFilters);

        FilterWeights = zeros(R,S,2,2,NumFilters);

        TargetPowerAll = zeros(S,2,2);


        %% 5.2. Historical filtered FC extraction

        for s = 1:S

            U = double(Data.U{s});

            Lambda = LambdaAll(:,s);

            for session = 1:2

                XHat = double(XHatCache{s,session});

                PSD = double(PSDCache(:,s,session));

                TotalPower = sum(PSD);

                TargetPowerLow = ...
                    sum(PSD(1:K))/TotalPower;

                TargetPowerHigh = ...
                    sum(PSD(R-K+1:R))/TotalPower;

                TargetPowerAll(s,session,1) = ...
                    TargetPowerLow;

                TargetPowerAll(s,session,2) = ...
                    TargetPowerHigh;

                for f = 1:NumFilters

                    Method = FilterMethods{f};

                    Criterion = FilterCriteria{f};

                    for direction = 1:2

                        if direction == 1

                            Direction = 'low';

                            TargetPower = TargetPowerLow;

                        else

                            Direction = 'high';

                            TargetPower = TargetPowerHigh;
                        end

                        if strcmp(Criterion,'indices')

                            Target = K;

                        else

                            Target = TargetPower;
                        end

                        % Archived historical spectral
                        % filter implementation.
                        [h,Info] = ...
                            GSPTB_ComputeSpectralFilter_Original( ...
                            Lambda,Method,Direction, ...
                            Criterion,Target,PSD);

                        assert(all(isfinite(h)) && ...
                            all(h >= 0) && all(h <= 1));

                        % Original weighted reconstruction.
                        XFiltered = (XHat.*h')*U';

                        % Original FC computation.
                        F = corr(XFiltered);

                        ZeroVar = ...
                            std(XFiltered,0,1) < eps;

                        F(ZeroVar,:) = 0;

                        F(:,ZeroVar) = 0;

                        assert(all(isfinite(F(:))));

                        % Original implicit conversion
                        % to the single-precision matrix.
                        FC{session,direction,f}(s,:) = ...
                            F(Mask);

                        EffectiveK(s,session,direction,f) = ...
                            Info.EffectiveK;

                        RetainedPower(s,session,direction,f) = ...
                            Info.RetainedPower;

                        FilterWeights(:,s,session, ...
                            direction,f) = h;
                    end
                end
            end
        end

        Trace.Filters{k} = FilterWeights;

        Trace.Features{k} = FC;

        Trace.EffectiveK{k} = EffectiveK;

        Trace.RetainedPower{k} = RetainedPower;

        Trace.TargetPower{k} = TargetPowerAll;


        %% 5.3. Historical kernel and KRR computation

        for session = 1:2

            PredOptsSession = PredOpts;

            if session == 1

                PredOptsSession.Covariate = ...
                    PredOpts.Covariate_REST1;

            else

                PredOptsSession.Covariate = ...
                    PredOpts.Covariate_REST2;
            end

            for f = 1:NumFilters

                for direction = 1:2

                    Features = FC{session,direction,f};

                    % Original Pearson similarity.
                    Ker = corr(double(Features'));

                    assert(all(isfinite(Ker(:))));

                    Trace.Kernels{ ...
                        k,session,direction,f} = Ker;

                    % Archived historical KRR
                    % implementation.
                    Pred = ...
                        GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                        Ker,B,PredOptsSession);

                    Results.R2(k,:,:,session,direction,f) = ...
                        reshape(Pred.R2, ...
                        1,NumOuter,NumFactors);

                    Results.R2_Cova(k,:,:,session,direction,f) = ...
                        reshape(Pred.R2_Cova, ...
                        1,NumOuter,NumFactors);

                    Results.LambdaOpt(k,:,:,session,direction,f) = ...
                        reshape(Pred.LambdaOpt, ...
                        1,NumOuter,NumFactors);

                    Results.EffectiveK(k,session,direction,f) = ...
                        mean(EffectiveK(:,session,direction,f));

                    Results.RetainedPower(k,session,direction,f) = ...
                        mean(RetainedPower(:,session,direction,f));
                end
            end
        end

        Results.Runtime(k) = toc(CutoffTimer);

        Results.Completed(k) = true;

        fprintf(['Historical K = %d completed ' ...
            'in %.2f seconds\n'], ...
            K,Results.Runtime(k));
    end
end