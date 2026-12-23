% Validate_Layer2
%
% Description:
%   Integration validation of the migrated Paper 3
%   Layer 2 production script.
%
%   Executes the actual migrated production script
%   on a reduced empirical cohort and compares its
%   intermediate and final results against a
%   historical computational reference.
%
%   All five structural connectivity properties
%   investigated in the manuscript are included.
%
%   The historical reference uses the original
%   normalized Laplacian, harmonic computation,
%   rectangular filtering and KRR implementations,
%   together with inline Pearson kernel computation.
%
%   Additional tests assess checkpoint recovery
%   across structural properties and rejection of
%   incompatible checkpoints.
%
% Notes:
%   - Uses 60 empirical participants.
%   - Uses five representative spectral cutoffs.
%   - Includes all five structural properties.
%   - Both workflows use identical consolidated
%     inputs and family-aware prediction partitions.
%   - Native numerical precision is preserved.
%   - Exact agreement is required for intermediate
%     numerical quantities and selected lambdas.
%   - A tolerance of 1e-12 is permitted for the
%     FD-adjusted coefficients of determination.
%   - Temporary output files are isolated from
%     production scientific results.
%
% Dependencies:
%   Script_Layer2
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeNormalizedLaplacian_Original
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeSortedHarmonics_Original
%   GSPTB_ComputeFilteredFC
%   GSPTB_ComputeFilteredFC_Original
%   GSPTB_KernelRidgeRegression_MultiTarget_Original
%
% See also:
%   Validate_Layer6
%   Validate_Layer7



%% 1. Validation initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RepositoryRoot = fileparts( ...
    fileparts(mfilename('fullpath')));

ScriptFile = fullfile( ...
    RepositoryRoot,'scripts','Script_Layer2.m');

assert(isfile(ScriptFile), ...
    'Could not locate Script_Layer2.m.');

RequiredFunctions = { ...
    'GSPTB_ComputeNormalizedLaplacian_Original', ...
    'GSPTB_ComputeSortedHarmonics_Original', ...
    'GSPTB_ComputeFilteredFC_Original', ...
    'GSPTB_KernelRidgeRegression_MultiTarget_Original'};

for f = 1:numel(RequiredFunctions)

    assert(exist(RequiredFunctions{f},'file') == 2, ...
        'Missing historical function: %s.', ...
        RequiredFunctions{f});
end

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


TraceFilename = 'Layer2_ValidationTrace.mat';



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

NumEdges = R*(R-1)/2;


assert(S == 60);

assert(R == 216);

assert(NumK == 5);



%% 2.2. Structural property configuration

% Independently retain the historical property
% indices and result labels.
PropIndices = [1,3,5,6,7];

PropNames = { ...
    'FiberCount', ...
    'NormalizedFiberDensity', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};


InputPropertyNames = { ...
    'NumberOfFibers', ...
    'NormalizedFiberDensity', ...
    'MedianFiberLength', ...
    'MedianFA', ...
    'MedianADC'};


NumProperties = numel(PropIndices);


assert(isequal( ...
    Cfg.Structural.PropertyIndices,PropIndices));

assert(isequal( ...
    Cfg.Structural.PropertyNames(PropIndices), ...
    InputPropertyNames));



%% 2.3. Family-aware reduced-cohort partitions

Splits = CreateReducedSplits( ...
    Data.FamilyKernel,NumOuter,NumInner);



%% 2.4. Validation summary

fprintf('\nLayer 2 integration validation\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Structural properties: %d\n',NumProperties);

fprintf('Spectral cutoffs: ');

fprintf('%d ',KValues);

fprintf('\n');

fprintf('Outer splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',NumInner);

fprintf('Regularization values: %d\n', ...
    numel(Cfg.Prediction.Lambda));



%% 3. Historical computational reference

fprintf('\nExecuting historical Layer 2 reference...\n');


HistoricalTimer = tic;


[HistoricalResults,HistoricalTrace,HistoricalPredOpts] = ...
    HistoricalLayer2(Cfg,Data,Root,Splits);


HistoricalTime = toc(HistoricalTimer);


fprintf('Historical workflow completed: %.2f seconds\n', ...
    HistoricalTime);


% Release original input data before executing the
% migrated production script.
clear Data;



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


fprintf('\nExecuting migrated Layer 2 script...\n');


ProductionTimer = tic;


RunProductionScript(ScriptFile,ExecutionOpts);


ProductionTime = toc(ProductionTimer);


fprintf('Migrated workflow completed: %.2f seconds\n', ...
    ProductionTime);



%% 4.1. Load scientific result archives

Migrated = struct();

MigratedResults = struct();

ResultFiles = cell(NumProperties,1);


for p = 1:NumProperties

    Property = PropNames{p};


    ResultFiles{p} = fullfile( ...
        ProductionDirectory, ...
        sprintf('Paper3_Property_%s.mat',Property));


    assert(isfile(ResultFiles{p}), ...
        'Missing result archive: %s.',Property);


    Migrated.(Property) = load(ResultFiles{p});


    MigratedResults.(Property) = ...
        Migrated.(Property).Results;
end


MigratedPredOpts = Migrated.(PropNames{1}).PredOpts;



%% 4.2. Load validation intermediates

TraceFile = fullfile( ...
    ProductionDirectory,TraceFilename);


assert(isfile(TraceFile));


TraceData = load(TraceFile,'ValidationTrace');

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


assert(isequal(MigratedTrace.PropIndices,PropIndices));

assert(isequal(MigratedTrace.PropNames,PropNames));

assert(isequal( ...
    MigratedTrace.InputPropertyNames,InputPropertyNames));


fprintf('\nNative FD covariate precision:\n');

fprintf('REST1: %s\n', ...
    class(HistoricalPredOpts.Covariate_REST1));

fprintf('REST2: %s\n', ...
    class(HistoricalPredOpts.Covariate_REST2));


TestsPassed = TestsPassed+1;

fprintf('Test 1: Initialization -- PASS\n');



%% 5.2. Test 2 - Structural connectivity matrices

StructuralCounts = zeros(NumProperties,1);

StructuralMaxErrors = zeros(NumProperties,1);


fprintf('\nStructural connectivity precision:\n');


for p = 1:NumProperties

    Property = PropNames{p};


    HistoricalProperty = ...
        HistoricalTrace.Properties.(Property);

    MigratedProperty = ...
        MigratedTrace.Properties.(Property);


    fprintf('%s: %s\n',Property, ...
        class(HistoricalProperty.Adj{1}));


    for s = 1:S

        Error = CompareExact( ...
            HistoricalProperty.Adj{s}, ...
            MigratedProperty.Adj{s}, ...
            'Structural connectivity');


        StructuralMaxErrors(p) = max( ...
            StructuralMaxErrors(p),Error);

        StructuralCounts(p) = ...
            StructuralCounts(p)+1;
    end
end


assert(sum(StructuralCounts) == S*NumProperties);


TestsPassed = TestsPassed+1;

fprintf('Test 2: Structural connectivity -- PASS\n');



%% 5.3. Test 3 - Normalized graph Laplacians

LaplacianCounts = zeros(NumProperties,1);

LaplacianMaxErrors = zeros(NumProperties,1);

LaplacianSymmetryErrors = zeros(NumProperties,1);


for p = 1:NumProperties

    Property = PropNames{p};


    HistoricalProperty = ...
        HistoricalTrace.Properties.(Property);

    MigratedProperty = ...
        MigratedTrace.Properties.(Property);


    for s = 1:S

        HistoricalL = HistoricalProperty.L{s};

        MigratedL = MigratedProperty.L{s};


        Error = CompareExact( ...
            HistoricalL,MigratedL, ...
            'Normalized graph Laplacian');


        LaplacianMaxErrors(p) = max( ...
            LaplacianMaxErrors(p),Error);

        LaplacianCounts(p) = ...
            LaplacianCounts(p)+1;


        % Report the numerical asymmetry before
        % explicit symmetrization in the harmonic
        % computation function.
        L = double(MigratedL);


        SymmetryError = max( ...
            abs(L-L'),[],'all');


        LaplacianSymmetryErrors(p) = max( ...
            LaplacianSymmetryErrors(p), ...
            SymmetryError);
    end
end


assert(sum(LaplacianCounts) == S*NumProperties);


TestsPassed = TestsPassed+1;

fprintf('Test 3: Normalized Laplacians -- PASS\n');



%% 5.4. Test 4 - Harmonics and eigenvalues

HarmonicCounts = zeros(NumProperties,1);

HarmonicMaxErrors = zeros(NumProperties,1);

EigenvalueCounts = zeros(NumProperties,1);

EigenvalueMaxErrors = zeros(NumProperties,1);

OrthogonalityErrors = zeros(NumProperties,1);

EigenResidualErrors = zeros(NumProperties,1);

MinimumEigenvalues = inf(NumProperties,1);

MaximumEigenvalues = -inf(NumProperties,1);


fprintf('\nHarmonic basis precision:\n');


for p = 1:NumProperties

    Property = PropNames{p};


    HistoricalProperty = ...
        HistoricalTrace.Properties.(Property);

    MigratedProperty = ...
        MigratedTrace.Properties.(Property);


    fprintf('%s: %s\n',Property, ...
        class(MigratedProperty.U{1}));


    for s = 1:S

        Error = CompareExact( ...
            HistoricalProperty.U{s}, ...
            MigratedProperty.U{s}, ...
            'Individualized harmonic basis');


        HarmonicMaxErrors(p) = max( ...
            HarmonicMaxErrors(p),Error);

        HarmonicCounts(p) = ...
            HarmonicCounts(p)+1;


        Error = CompareExact( ...
            HistoricalProperty.Lambda{s}, ...
            MigratedProperty.Lambda{s}, ...
            'Ordered eigenvalues');


        EigenvalueMaxErrors(p) = max( ...
            EigenvalueMaxErrors(p),Error);

        EigenvalueCounts(p) = ...
            EigenvalueCounts(p)+1;


        % Independently assess the numerical quality
        % of the migrated eigendecomposition.
        U = double(MigratedProperty.U{s});

        Lambda = double( ...
            MigratedProperty.Lambda{s});

        L = double(MigratedProperty.L{s});


        L = (L+L')/2;


        OrthogonalityError = ...
            norm(U'*U-eye(R),'fro')/sqrt(R);


        EigenResidual = ...
            norm(L*U-U.*Lambda','fro') / ...
            max(1,norm(L,'fro'));


        OrthogonalityErrors(p) = max( ...
            OrthogonalityErrors(p), ...
            OrthogonalityError);

        EigenResidualErrors(p) = max( ...
            EigenResidualErrors(p),EigenResidual);


        MinimumEigenvalues(p) = min( ...
            MinimumEigenvalues(p),min(Lambda));

        MaximumEigenvalues(p) = max( ...
            MaximumEigenvalues(p),max(Lambda));


        assert(all(diff(Lambda) >= 0), ...
            'Eigenvalues are not sorted.');


        % Precision-dependent diagnostic tolerances.
        if isa(MigratedProperty.U{s},'single')

            HarmonicTolerance = 1e-5;

        else

            HarmonicTolerance = 1e-10;
        end


        assert(OrthogonalityError <= ...
            HarmonicTolerance);

        assert(EigenResidual <= HarmonicTolerance);


        % The normalized Laplacian spectrum should
        % lie within [0,2], up to numerical error.
        assert(min(Lambda) >= -HarmonicTolerance);

        assert(max(Lambda) <= 2+HarmonicTolerance);
    end
end


assert(sum(HarmonicCounts) == S*NumProperties);

assert(sum(EigenvalueCounts) == S*NumProperties);


TestsPassed = TestsPassed+1;

fprintf('Test 4: Harmonics and eigenvalues -- PASS\n');



%% 5.5. Test 5 - Individual filtered FC matrices

% Reload functional data to independently compare
% the full filtered FC matrices.
%
% The production trace stores vectorized FC
% features rather than full participant-level
% FC matrices, limiting validation memory use.
Data = GSPTB_LoadPaper3Data(Cfg,Root);


PairedFCCounts = zeros(NumProperties,1);

IndividualFCCounts = zeros(NumProperties,1);

IndividualFCMaxErrors = zeros(NumProperties,1);


FCComparisonTimer = tic;


for p = 1:NumProperties

    Property = PropNames{p};


    fprintf('\nComparing individual FC: %s\n',Property);


    HistoricalProperty = ...
        HistoricalTrace.Properties.(Property);

    MigratedProperty = ...
        MigratedTrace.Properties.(Property);


    for s = 1:S

        HistoricalU = HistoricalProperty.U{s};

        MigratedU = MigratedProperty.U{s};


        for session = 1:NumSessions

            if session == 1

                X = Data.X_REST1{s};

            else

                X = Data.X_REST2{s};
            end


            FD = Data.FramewiseDisplacement(:,s, ...
                (session-1)*2+(1:2));


            for k = 1:NumK

                K = KValues(k);


                % Historical rectangular filtering.
                [HistoricalFL,HistoricalFH] = ...
                    GSPTB_ComputeFilteredFC_Original( ...
                    HistoricalU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);


                % Revised rectangular filtering.
                [MigratedFL,MigratedFH] = ...
                    GSPTB_ComputeFilteredFC( ...
                    MigratedU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);


                ErrorLow = CompareExact( ...
                    HistoricalFL,MigratedFL, ...
                    'Individual low-pass FC');

                ErrorHigh = CompareExact( ...
                    HistoricalFH,MigratedFH, ...
                    'Individual high-pass FC');


                IndividualFCMaxErrors(p) = max( ...
                    [IndividualFCMaxErrors(p), ...
                    ErrorLow,ErrorHigh]);


                PairedFCCounts(p) = ...
                    PairedFCCounts(p)+1;

                IndividualFCCounts(p) = ...
                    IndividualFCCounts(p)+2;


                assert(all(isfinite(MigratedFL(:))));

                assert(all(isfinite(MigratedFH(:))));


                % Both filters retain all harmonics
                % at the terminal spectral cutoff.
                if K == R

                    CompareExact( ...
                        MigratedFL,MigratedFH, ...
                        'Terminal full-spectrum FC');
                end
            end
        end
    end
end


FCComparisonTime = toc(FCComparisonTimer);


assert(sum(PairedFCCounts) == ...
    NumProperties*S*NumSessions*NumK);

assert(sum(IndividualFCCounts) == ...
    NumProperties*S*NumSessions*NumK*NumDirections);


% Functional data are no longer required.
clear Data X FD;


TestsPassed = TestsPassed+1;

fprintf('Test 5: Individual filtered FC -- PASS\n');



%% 5.6. Test 6 - Cohort-level FC features

FeatureCounts = zeros(NumProperties,1);

FeatureMaxErrors = zeros(NumProperties,1);


for p = 1:NumProperties

    Property = PropNames{p};


    HistoricalProperty = ...
        HistoricalTrace.Properties.(Property);

    MigratedProperty = ...
        MigratedTrace.Properties.(Property);


    for k = 1:NumK

        for session = 1:NumSessions

            for direction = 1:NumDirections

                HistoricalFC = ...
                    HistoricalProperty.Features{k}{ ...
                    session,direction};

                MigratedFC = ...
                    MigratedProperty.Features{k}{ ...
                    session,direction};


                assert(isequal( ...
                    size(MigratedFC),[S,NumEdges]));

                assert(isa(MigratedFC,'single'));

                assert(all(isfinite(MigratedFC(:))));


                Error = CompareExact( ...
                    HistoricalFC,MigratedFC, ...
                    'Cohort-level FC features');


                FeatureMaxErrors(p) = max( ...
                    FeatureMaxErrors(p),Error);

                FeatureCounts(p) = ...
                    FeatureCounts(p)+1;
            end


            % Full-spectrum low- and high-pass
            % feature matrices must coincide.
            if KValues(k) == R

                CompareExact( ...
                    MigratedProperty.Features{k}{session,1}, ...
                    MigratedProperty.Features{k}{session,2}, ...
                    'Terminal full-spectrum features');
            end
        end
    end
end


assert(sum(FeatureCounts) == ...
    NumProperties*NumK*NumSessions*NumDirections);


TestsPassed = TestsPassed+1;

fprintf('Test 6: Cohort-level FC features -- PASS\n');



%% 5.7. Test 7 - Subject similarity kernels

KernelCounts = zeros(NumProperties,1);

KernelMaxErrors = zeros(NumProperties,1);

KernelSymmetryErrors = zeros(NumProperties,1);

KernelDiagonalErrors = zeros(NumProperties,1);

MinimumKernelEigenvalues = inf(NumProperties,1);


for p = 1:NumProperties

    Property = PropNames{p};


    HistoricalProperty = ...
        HistoricalTrace.Properties.(Property);

    MigratedProperty = ...
        MigratedTrace.Properties.(Property);


    for k = 1:NumK

        for session = 1:NumSessions

            for direction = 1:NumDirections

                HistoricalKer = ...
                    HistoricalProperty.Kernels{ ...
                    k,session,direction};

                MigratedKer = ...
                    MigratedProperty.Kernels{ ...
                    k,session,direction};


                assert(isequal(size(MigratedKer),[S,S]));

                assert(all(isfinite(MigratedKer(:))));


                Error = CompareExact( ...
                    HistoricalKer,MigratedKer, ...
                    'Subject similarity kernel');


                KernelMaxErrors(p) = max( ...
                    KernelMaxErrors(p),Error);

                KernelCounts(p) = ...
                    KernelCounts(p)+1;


                SymmetryError = max(abs( ...
                    MigratedKer-MigratedKer'),[],'all');

                DiagonalError = max(abs( ...
                    diag(MigratedKer)-1));


                Eigenvalues = eig( ...
                    (MigratedKer+MigratedKer')/2);


                KernelSymmetryErrors(p) = max( ...
                    KernelSymmetryErrors(p), ...
                    SymmetryError);

                KernelDiagonalErrors(p) = max( ...
                    KernelDiagonalErrors(p), ...
                    DiagonalError);

                MinimumKernelEigenvalues(p) = min( ...
                    MinimumKernelEigenvalues(p), ...
                    min(Eigenvalues));


                assert(SymmetryError <= Tolerance);

                assert(DiagonalError <= Tolerance);

                assert(min(Eigenvalues) >= -1e-10);
            end
        end
    end
end


assert(sum(KernelCounts) == sum(FeatureCounts));


TestsPassed = TestsPassed+1;

fprintf('Test 7: Subject similarity kernels -- PASS\n');



%% 5.8. Test 8 - Behavioral prediction

PredictionFields = {'R2','R2_Cova','LambdaOpt'};

NumPredictionFields = numel(PredictionFields);


PredictionCounts = zeros( ...
    NumProperties,NumPredictionFields);

PredictionExactCounts = zeros( ...
    NumProperties,NumPredictionFields);

PredictionMaxErrors = zeros( ...
    NumProperties,NumPredictionFields);


ExpectedPredictionCount = ...
    NumK*NumOuter*NumFactors* ...
    NumSessions*NumDirections;


for p = 1:NumProperties

    Property = PropNames{p};


    fprintf('\nPrediction comparisons: %s\n',Property);


    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        HistoricalValue = ...
            HistoricalResults.(Property).(Field);

        MigratedValue = ...
            MigratedResults.(Property).(Field);


        assert(isequal( ...
            size(HistoricalValue),size(MigratedValue)));

        assert(strcmp( ...
            class(HistoricalValue),class(MigratedValue)));


        % No intentionally invalid configurations
        % are expected for this methodological layer.
        assert(all(isfinite(HistoricalValue(:))));

        assert(all(isfinite(MigratedValue(:))));


        Difference = abs( ...
            HistoricalValue-MigratedValue);


        PredictionCounts(p,m) = numel(Difference);

        PredictionExactCounts(p,m) = ...
            nnz(Difference == 0);

        PredictionMaxErrors(p,m) = ...
            max(Difference(:));


        assert(PredictionCounts(p,m) == ...
            ExpectedPredictionCount);


        if strcmp(Field,'R2_Cova')

            assert(PredictionMaxErrors(p,m) ...
                <= Tolerance);

        else

            assert(PredictionMaxErrors(p,m) == 0);
        end


        fprintf(['%s: exact=%d/%d, ' ...
            'maximum error=%.9g\n'], ...
            Field,PredictionExactCounts(p,m), ...
            PredictionCounts(p,m), ...
            PredictionMaxErrors(p,m));
    end
end


TestsPassed = TestsPassed+1;

fprintf('Test 8: Behavioral prediction -- PASS\n');



%% 5.9. Test 9 - Terminal full-spectrum consistency

% At K = R, both filtering directions retain the
% complete harmonic basis. Within each property,
% the corresponding prediction results must agree.
%
% Across different structural properties, complete
% reconstruction is mathematically equivalent,
% but native-precision arithmetic may introduce
% small numerical differences.


TerminalDirectionCounts = 0;

TerminalFeatureMaxErrors = zeros(NumProperties,1);

TerminalKernelMaxErrors = zeros(NumProperties,1);

TerminalPredictionMaxErrors = zeros( ...
    NumProperties,NumPredictionFields);


ReferenceProperty = 'NormalizedFiberDensity';

ReferenceTrace = ...
    MigratedTrace.Properties.(ReferenceProperty);

ReferenceResults = ...
    MigratedResults.(ReferenceProperty);


for p = 1:NumProperties

    Property = PropNames{p};


    CurrentTrace = ...
        MigratedTrace.Properties.(Property);

    CurrentResults = MigratedResults.(Property);


    for session = 1:NumSessions

        % Exact low/high agreement within each
        % structural property.
        CompareExact( ...
            CurrentTrace.Kernels{end,session,1}, ...
            CurrentTrace.Kernels{end,session,2}, ...
            'Terminal low/high kernels');


        for m = 1:NumPredictionFields

            Field = PredictionFields{m};


            CompareExact( ...
                CurrentResults.(Field)( ...
                end,:,:,session,1), ...
                CurrentResults.(Field)( ...
                end,:,:,session,2), ...
                'Terminal low/high predictions');


            TerminalDirectionCounts = ...
                TerminalDirectionCounts+1;
        end


        % Diagnostic comparison across structural
        % properties, relative to normalized fiber
        % density.
        CurrentFC = double( ...
            CurrentTrace.Features{end}{session,1});

        ReferenceFC = double( ...
            ReferenceTrace.Features{end}{session,1});


        Error = max(abs( ...
            CurrentFC-ReferenceFC),[],'all');


        TerminalFeatureMaxErrors(p) = max( ...
            TerminalFeatureMaxErrors(p),Error);


        Error = max(abs( ...
            CurrentTrace.Kernels{end,session,1}- ...
            ReferenceTrace.Kernels{end,session,1}), ...
            [],'all');


        TerminalKernelMaxErrors(p) = max( ...
            TerminalKernelMaxErrors(p),Error);


        for m = 1:NumPredictionFields

            Field = PredictionFields{m};


            CurrentValue = CurrentResults.(Field)( ...
                end,:,:,session,1);

            ReferenceValue = ReferenceResults.(Field)( ...
                end,:,:,session,1);


            Error = max(abs( ...
                CurrentValue-ReferenceValue),[],'all');


            TerminalPredictionMaxErrors(p,m) = max( ...
                TerminalPredictionMaxErrors(p,m),Error);
        end
    end
end


assert(TerminalDirectionCounts == ...
    NumProperties*NumSessions*NumPredictionFields);


TestsPassed = TestsPassed+1;

fprintf('Test 9: Terminal full-spectrum consistency -- PASS\n');



%% 5.10. Test 10 - Metadata and MAT-file storage

MetadataFields = { ...
    'PropertyIndex', ...
    'PropertyName', ...
    'KValues', ...
    'FactorNames', ...
    'SubjectIndices'};


MetadataCount = 0;


ExpectedDimensions = [ ...
    NumK,NumOuter,NumFactors, ...
    NumSessions,NumDirections];


for p = 1:NumProperties

    Property = PropNames{p};


    Current = Migrated.(Property);

    CurrentResults = Current.Results;


    for m = 1:numel(MetadataFields)

        Field = MetadataFields{m};


        assert(isequaln( ...
            HistoricalResults.(Property).(Field), ...
            CurrentResults.(Field)), ...
            'Metadata mismatch: %s, %s.', ...
            Property,Field);


        MetadataCount = MetadataCount+1;
    end


    for m = 1:NumPredictionFields

        assert(isequal( ...
            size(CurrentResults.(PredictionFields{m})), ...
            ExpectedDimensions));
    end


    assert(all(CurrentResults.Completed));

    assert(islogical(CurrentResults.Completed));

    assert(isequal( ...
        size(CurrentResults.Completed),[NumK,1]));

    assert(isequal( ...
        size(CurrentResults.Runtime),[NumK,1]));

    assert(all(isfinite(CurrentResults.Runtime)));

    assert(all(CurrentResults.Runtime >= 0));


    % Verify the saved MAT-file organization.
    Variables = whos('-file',ResultFiles{p});


    assert(isequal( ...
        sort({Variables.name}), ...
        sort({'Results','PredOpts','Cfg'})));


    assert(isequaln(Current.Cfg,Cfg));

    assert(isequaln(Current.PredOpts,MigratedPredOpts));

    assert(isequaln(Current.PredOpts.Splits,Splits));

    assert(~Current.PredOpts.IncludeIntercept);
end


TraceVariables = whos('-file',TraceFile);


assert(isequal( ...
    {TraceVariables.name},{'ValidationTrace'}));


assert(MetadataCount == ...
    NumProperties*numel(MetadataFields));


% Verify that exactly the expected scientific
% result archives were generated.
ScientificFiles = dir(fullfile( ...
    ProductionDirectory,'Paper3_Property_*.mat'));


assert(numel(ScientificFiles) == NumProperties);


TestsPassed = TestsPassed+1;

fprintf('Test 10: Metadata and MAT-file storage -- PASS\n');



%% 6. Checkpoint recovery validation


%% 6.1. Test 11 - Recover an incomplete execution

fprintf('\nTesting checkpoint recovery...\n');


% Simulate the following interrupted execution:
%
%   FiberCount:              complete
%   NormalizedFiberDensity:  complete
%   MedianLength:            first 3 cutoffs complete
%   MedianFA:                not started
%   MedianADC:               not started


NumCompletedProperties = 2;

PartialPropertyIndex = 3;

NumCompletedCutoffs = 3;

Remaining = NumCompletedCutoffs+1:NumK;


for p = 1:NumCompletedProperties

    copyfile(ResultFiles{p},ResumeDirectory);
end


PartialProperty = PropNames{PartialPropertyIndex};

Checkpoint = Migrated.(PartialProperty);


Checkpoint.Results.Completed(Remaining) = false;

Checkpoint.Results.Runtime(Remaining) = NaN;


for m = 1:NumPredictionFields

    Field = PredictionFields{m};


    Checkpoint.Results.(Field)( ...
        Remaining,:,:,:,:) = NaN;
end


PartialFile = fullfile( ...
    ResumeDirectory, ...
    sprintf('Paper3_Property_%s.mat',PartialProperty));


save(PartialFile,'-struct','Checkpoint','-v7.3');


ResumeOpts = ExecutionOpts;

ResumeOpts.DataDirSave = ResumeDirectory;

ResumeOpts.Resume = true;


ResumeTimer = tic;


RunProductionScript(ScriptFile,ResumeOpts);


ResumeTime = toc(ResumeTimer);


Recovered = struct();

RecoveredCounts = zeros(NumProperties,1);


for p = 1:NumProperties

    Property = PropNames{p};


    File = fullfile(ResumeDirectory, ...
        sprintf('Paper3_Property_%s.mat',Property));


    assert(isfile(File));


    Recovered.(Property) = load(File);


    Current = Recovered.(Property);

    Original = Migrated.(Property);


    % All scientific results must agree with the
    % uninterrupted migrated execution.
    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        CompareExact( ...
            Original.Results.(Field), ...
            Current.Results.(Field), ...
            ['Recovered ',Property,' ',Field]);


        RecoveredCounts(p) = RecoveredCounts(p)+ ...
            numel(Current.Results.(Field));
    end


    for m = 1:numel(MetadataFields)

        Field = MetadataFields{m};


        assert(isequaln( ...
            Original.Results.(Field), ...
            Current.Results.(Field)));
    end


    assert(isequaln(Current.Cfg,Original.Cfg));

    assert(isequaln(Current.PredOpts,Original.PredOpts));

    assert(all(Current.Results.Completed));

    assert(all(isfinite(Current.Results.Runtime)));

    assert(all(Current.Results.Runtime >= 0));


    if p <= NumCompletedProperties

        % Previously completed properties must
        % remain entirely unchanged.
        assert(isequaln(Current,Original));


    elseif p == PartialPropertyIndex

        % Previously completed cutoffs within the
        % partial property must remain unchanged.
        assert(isequaln( ...
            Current.Results.Runtime(1:NumCompletedCutoffs), ...
            Original.Results.Runtime(1:NumCompletedCutoffs)));
    end
end


% Inspect the trace of the resumed execution.
ResumeTraceFile = fullfile( ...
    ResumeDirectory,TraceFilename);

ResumeTraceData = load( ...
    ResumeTraceFile,'ValidationTrace');

ResumeTrace = ResumeTraceData.ValidationTrace;


% Completed properties must not have been
% recomputed.
for p = 1:NumCompletedProperties

    assert(~isfield( ...
        ResumeTrace.Properties,PropNames{p}));
end


assert(numel(fieldnames(ResumeTrace.Properties)) == ...
    NumProperties-NumCompletedProperties);


% Validate the recomputed properties and cutoffs.
RecoveredKernelCount = 0;


for p = PartialPropertyIndex:NumProperties

    Property = PropNames{p};


    CurrentTrace = ...
        ResumeTrace.Properties.(Property);

    OriginalTrace = ...
        MigratedTrace.Properties.(Property);


    if p == PartialPropertyIndex

        StartK = NumCompletedCutoffs+1;


        assert(all(cellfun(@isempty, ...
            CurrentTrace.Features(1:NumCompletedCutoffs))));


        EmptyKernels = CurrentTrace.Kernels( ...
            1:NumCompletedCutoffs,:,:);


        assert(all(cellfun(@isempty,EmptyKernels(:))));

    else

        StartK = 1;
    end


    for s = 1:S

        CompareExact( ...
            OriginalTrace.U{s},CurrentTrace.U{s}, ...
            'Recovered harmonic basis');

        CompareExact( ...
            OriginalTrace.Lambda{s}, ...
            CurrentTrace.Lambda{s}, ...
            'Recovered eigenvalues');
    end


    for k = StartK:NumK

        for session = 1:NumSessions

            for direction = 1:NumDirections

                CompareExact( ...
                    OriginalTrace.Features{k}{ ...
                    session,direction}, ...
                    CurrentTrace.Features{k}{ ...
                    session,direction}, ...
                    'Recovered FC features');


                CompareExact( ...
                    OriginalTrace.Kernels{ ...
                    k,session,direction}, ...
                    CurrentTrace.Kernels{ ...
                    k,session,direction}, ...
                    'Recovered subject kernel');


                RecoveredKernelCount = ...
                    RecoveredKernelCount+1;
            end
        end
    end
end


ExpectedRecoveredCutoffs = ...
    (NumK-NumCompletedCutoffs)+ ...
    (NumProperties-PartialPropertyIndex)*NumK;


assert(RecoveredKernelCount == ...
    ExpectedRecoveredCutoffs* ...
    NumSessions*NumDirections);


% Rerun the now-complete collection of checkpoints.
% No scientific result archive should be changed.
RunProductionScript(ScriptFile,ResumeOpts);


for p = 1:NumProperties

    Property = PropNames{p};


    File = fullfile(ResumeDirectory, ...
        sprintf('Paper3_Property_%s.mat',Property));


    assert(isequaln( ...
        load(File),Recovered.(Property)));
end


TestsPassed = TestsPassed+1;

fprintf('Test 11: Checkpoint recovery -- PASS\n');


clear ResumeTrace ResumeTraceData CurrentTrace;
clear OriginalTrace Recovered;



%% 6.2. Test 12 - Reject incompatible checkpoints

fprintf('\nTesting incompatible checkpoints...\n');


InvalidOpts = ExecutionOpts;

InvalidOpts.DataDirSave = InvalidDirectory;

InvalidOpts.Resume = true;


% Place the incompatible checkpoint at the first
% structural property, so rejection occurs before
% any subsequent property is processed.
InvalidFile = fullfile(InvalidDirectory, ...
    'Paper3_Property_FiberCount.mat');


BaseCheckpoint = Migrated.FiberCount;

NumRejected = 0;



% Case 1: Incompatible analysis configuration.
Invalid = BaseCheckpoint;

Invalid.Cfg.Data.ScrubbingThreshold = ...
    Invalid.Cfg.Data.ScrubbingThreshold/2;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint configuration differs.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 2: Incompatible prediction settings.
Invalid = BaseCheckpoint;

Invalid.PredOpts.Lambda = ...
    Invalid.PredOpts.Lambda*2;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint prediction settings differ.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 3: Incompatible structural property index.
Invalid = BaseCheckpoint;

Invalid.Results.PropertyIndex = 3;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: PropertyIndex.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 4: Incompatible structural property name.
Invalid = BaseCheckpoint;

Invalid.Results.PropertyName = 'MedianFA';


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: PropertyName.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 5: Incompatible result dimensions.
Invalid = BaseCheckpoint;

Invalid.Results.R2 = ...
    Invalid.Results.R2(1:end-1,:,:,:,:);


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Unexpected checkpoint dimensions: R2.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 6: Noncontiguous completion sequence.
Invalid = BaseCheckpoint;

Invalid.Results.Completed(2) = false;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint completion sequence is inconsistent.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 7: Existing output with resumption disabled.
Invalid = BaseCheckpoint;


save(InvalidFile,'-struct','Invalid','-v7.3');


NoResumeOpts = InvalidOpts;

NoResumeOpts.Resume = false;


AssertRejected( ...
    ScriptFile,NoResumeOpts, ...
    'Output file already exists.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;


assert(NumRejected == 7);


% Ensure that rejection did not generate result
% archives for subsequent structural properties.
InvalidFiles = dir(fullfile( ...
    InvalidDirectory,'Paper3_Property_*.mat'));


assert(numel(InvalidFiles) == 1);


TestsPassed = TestsPassed+1;

fprintf('Test 12: Incompatible checkpoints -- PASS\n');



%% 7. Validation summary


%% 7.1. Structural and spectral comparisons

fprintf('\nStructural and spectral comparisons:\n');


fprintf('%-24s %8s %8s %8s %8s\n', ...
    'Property','Adj','L','U','Lambda');


for p = 1:NumProperties

    fprintf('%-24s %8d %8d %8d %8d\n', ...
        PropNames{p}, ...
        StructuralCounts(p), ...
        LaplacianCounts(p), ...
        HarmonicCounts(p), ...
        EigenvalueCounts(p));
end


fprintf('Total structural matrices: %d\n', ...
    sum(StructuralCounts));

fprintf('Structural maximum error: %.9g\n', ...
    max(StructuralMaxErrors));


fprintf('Total normalized Laplacians: %d\n', ...
    sum(LaplacianCounts));

fprintf('Laplacian maximum error: %.9g\n', ...
    max(LaplacianMaxErrors));


fprintf('Total harmonic bases: %d\n', ...
    sum(HarmonicCounts));

fprintf('Harmonic maximum error: %.9g\n', ...
    max(HarmonicMaxErrors));


fprintf('Total eigenvalue vectors: %d\n', ...
    sum(EigenvalueCounts));

fprintf('Eigenvalue maximum error: %.9g\n', ...
    max(EigenvalueMaxErrors));



%% 7.2. Spectral numerical diagnostics

fprintf('\nSpectral numerical diagnostics:\n');


fprintf('%-24s %13s %13s %13s\n', ...
    'Property','Symmetry','Orthogonality','Residual');


for p = 1:NumProperties

    fprintf('%-24s %13.6g %13.6g %13.6g\n', ...
        PropNames{p}, ...
        LaplacianSymmetryErrors(p), ...
        OrthogonalityErrors(p), ...
        EigenResidualErrors(p));
end


fprintf('\nEigenvalue ranges:\n');


for p = 1:NumProperties

    fprintf('%-24s [%.9g, %.9g]\n', ...
        PropNames{p}, ...
        MinimumEigenvalues(p), ...
        MaximumEigenvalues(p));
end



%% 7.3. Filtered FC comparisons

fprintf('\nFiltered FC comparisons:\n');


fprintf('%-24s %10s %10s %10s\n', ...
    'Property','Paired','Individual','Features');


for p = 1:NumProperties

    fprintf('%-24s %10d %10d %10d\n', ...
        PropNames{p}, ...
        PairedFCCounts(p), ...
        IndividualFCCounts(p), ...
        FeatureCounts(p));
end


fprintf('Paired low/high FC computations: %d\n', ...
    sum(PairedFCCounts));

fprintf('Individual FC matrix comparisons: %d\n', ...
    sum(IndividualFCCounts));

fprintf('Individual FC maximum error: %.9g\n', ...
    max(IndividualFCMaxErrors));


fprintf('Cohort-level feature matrices: %d\n', ...
    sum(FeatureCounts));

fprintf('Feature maximum error: %.9g\n', ...
    max(FeatureMaxErrors));


fprintf('Individual FC comparison time: %.2f seconds\n', ...
    FCComparisonTime);



%% 7.4. Kernel comparisons

fprintf('\nKernel comparisons:\n');


fprintf('%-24s %10s %14s\n', ...
    'Property','Exact','MaxError');


for p = 1:NumProperties

    fprintf('%-24s %10d %14.9g\n', ...
        PropNames{p}, ...
        KernelCounts(p), ...
        KernelMaxErrors(p));
end


fprintf('Total exact kernel matches: %d\n', ...
    sum(KernelCounts));

fprintf('Kernel maximum error: %.9g\n', ...
    max(KernelMaxErrors));

fprintf('Maximum kernel symmetry error: %.9g\n', ...
    max(KernelSymmetryErrors));

fprintf('Maximum kernel diagonal error: %.9g\n', ...
    max(KernelDiagonalErrors));

fprintf('Minimum kernel eigenvalue: %.9g\n', ...
    min(MinimumKernelEigenvalues));



%% 7.5. Behavioral prediction comparisons

fprintf('\nPrediction comparisons:\n');


fprintf('%-14s %12s %12s %14s\n', ...
    'Field','Compared','Exact','MaxError');


for m = 1:NumPredictionFields

    fprintf('%-14s %12d %12d %14.9g\n', ...
        PredictionFields{m}, ...
        sum(PredictionCounts(:,m)), ...
        sum(PredictionExactCounts(:,m)), ...
        max(PredictionMaxErrors(:,m)));
end


fprintf('Total scalar prediction comparisons: %d\n', ...
    sum(PredictionCounts(:)));

fprintf('Total exact scalar comparisons: %d\n', ...
    sum(PredictionExactCounts(:)));



%% 7.6. Terminal full-spectrum diagnostics

fprintf('\nTerminal full-spectrum diagnostics:\n');

fprintf('Reference property: %s\n',ReferenceProperty);


fprintf('%-24s %12s %12s %12s %12s %12s\n', ...
    'Property','FC','Kernel','R2','R2_Cova','Lambda');


for p = 1:NumProperties

    fprintf(['%-24s %12.6g %12.6g %12.6g ' ...
        '%12.6g %12.6g\n'], ...
        PropNames{p}, ...
        TerminalFeatureMaxErrors(p), ...
        TerminalKernelMaxErrors(p), ...
        TerminalPredictionMaxErrors(p,1), ...
        TerminalPredictionMaxErrors(p,2), ...
        TerminalPredictionMaxErrors(p,3));
end


fprintf('Exact terminal low/high prediction checks: %d\n', ...
    TerminalDirectionCounts);



%% 7.7. Metadata and storage

fprintf('\nMetadata and storage:\n');


fprintf('Metadata fields compared: %d\n',MetadataCount);

fprintf('Scientific result archives: %d\n', ...
    numel(ScientificFiles));



%% 7.8. Checkpoint recovery

fprintf('\nCheckpoint recovery summary:\n');


fprintf('Completed properties preserved: %d\n', ...
    NumCompletedProperties);

fprintf('Partially completed properties recovered: 1\n');

fprintf('Previously completed cutoffs preserved: %d\n', ...
    NumCompletedCutoffs);

fprintf('Previously unstarted properties completed: %d\n', ...
    NumProperties-PartialPropertyIndex);

fprintf('Recomputed cutoffs: %d\n', ...
    ExpectedRecoveredCutoffs);

fprintf('Recomputed kernels: %d\n', ...
    RecoveredKernelCount);

fprintf('Exact recovered scalar outputs: %d\n', ...
    sum(RecoveredCounts));

fprintf('Incompatible checkpoints rejected: %d/7\n', ...
    NumRejected);

fprintf('Completed checkpoints unchanged: yes\n');

fprintf('Checkpoint recovery time: %.2f seconds\n', ...
    ResumeTime);



%% 7.9. Global validation outcome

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


fprintf('\nLayer 2 integration validation completed.\n');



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



%% Local function - Historical Layer 2 reference

function [Results_Property,Trace,PredOpts] = ...
    HistoricalLayer2(Cfg,Data,Root,Splits)

    % Reproduce the historical Layer 2 computational
    % workflow using the consolidated input archive
    % and reduced validation settings.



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


    FD = Data.FramewiseDisplacement;


    PredOpts.Covariate_REST1 = reshape( ...
        mean(FD(:,:,1:2),[1 3],'omitnan'),[],1);

    PredOpts.Covariate_REST2 = reshape( ...
        mean(FD(:,:,3:4),[1 3],'omitnan'),[],1);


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


    PropIndices = [1,3,5,6,7];

    PropNames = { ...
        'FiberCount', ...
        'NormalizedFiberDensity', ...
        'MedianLength', ...
        'MedianFA', ...
        'MedianADC'};


    NumProperties = numel(PropIndices);


    Results_Property = struct();


    Trace = struct();

    Trace.SubjectIndices = Data.SubjectIndices;

    Trace.RegionIndices = Data.RegionIndices;

    Trace.B = B;

    Trace.FamilyKernel = Data.FamilyKernel;

    Trace.Covariate_REST1 = PredOpts.Covariate_REST1;

    Trace.Covariate_REST2 = PredOpts.Covariate_REST2;

    Trace.Splits = Splits;

    Trace.Properties = struct();



    %% 2. Historical structural property loop

    for p = 1:NumProperties

        prop_OI = PropIndices(p);

        prop_name = PropNames{p};


        fprintf('\nHistorical property: %s\n',prop_name);



        %% 2.1. Structural connectivity and harmonics

        % Consolidated structural inputs replace the
        % original per-participant MAT-file loading.
        Data.Adj = GSPTB_LoadStructuralConnectivity( ...
            Cfg,Data,Root,prop_OI);


        Data.L = cell(S,1);

        Data.U = cell(S,1);

        Data.Lambda = cell(S,1);


        for s = 1:S

            Data.L{s} = ...
                GSPTB_ComputeNormalizedLaplacian_Original( ...
                Data.Adj{s});


            [Data.U{s},Data.Lambda{s}] = ...
                GSPTB_ComputeSortedHarmonics_Original( ...
                Data.L{s});
        end


        PropertyTrace = struct();

        PropertyTrace.Adj = Data.Adj;

        PropertyTrace.L = Data.L;

        PropertyTrace.U = Data.U;

        PropertyTrace.Lambda = Data.Lambda;


        PropertyTrace.Features = cell(NumK,1);

        PropertyTrace.Kernels = cell(NumK,2,2);



        %% 2.2. Historical result initialization

        Results = struct();

        Results.PropertyIndex = prop_OI;

        Results.PropertyName = prop_name;


        Results.R2 = NaN( ...
            NumK,NumOuter,NumFactors,2,2);

        Results.R2_Cova = NaN( ...
            NumK,NumOuter,NumFactors,2,2);

        Results.LambdaOpt = NaN( ...
            NumK,NumOuter,NumFactors,2,2);


        Results.KValues = KValues;

        Results.FactorNames = FactorNames;

        Results.SubjectIndices = Data.SubjectIndices;

        Results.Runtime = NaN(NumK,1);



        %% 2.3. Historical spectral cutoff loop

        for k = 1:NumK

            K = KValues(k);

            CutoffTimer = tic;



            %% 2.3.1. Historical feature allocation

            FC_Low = cell(1,2);

            FC_High = cell(1,2);


            for session = 1:2

                FC_Low{session} = ...
                    zeros(S,NumEdges,'single');

                FC_High{session} = ...
                    zeros(S,NumEdges,'single');
            end



            %% 2.3.2. Historical filtered FC

            for s = 1:S

                U = Data.U{s};


                for session = 1:2

                    if session == 1

                        X = Data.X_REST1{s};

                    else

                        X = Data.X_REST2{s};
                    end


                    FD = Data.FramewiseDisplacement(:,s, ...
                        (session-1)*2+(1:2));


                    [FL,FH] = ...
                        GSPTB_ComputeFilteredFC_Original( ...
                        U,X,FD,K, ...
                        Cfg.Data.ScrubbingThreshold);


                    assert(all(isfinite(FL(:))) && ...
                        all(isfinite(FH(:))));


                    % Preserve the original implicit
                    % conversion to single precision.
                    FC_Low{session}(s,:) = FL(Mask);

                    FC_High{session}(s,:) = FH(Mask);
                end
            end


            % Reorganize only the validation trace
            % to match the migrated feature layout.
            PropertyTrace.Features{k} = [ ...
                FC_Low(:),FC_High(:)];



            %% 2.3.3. Historical kernels and prediction

            for session = 1:2

                KerLow = corr(double(FC_Low{session}'));

                KerHigh = corr(double(FC_High{session}'));


                assert(all(isfinite(KerLow(:))) && ...
                    all(isfinite(KerHigh(:))));


                PropertyTrace.Kernels{k,session,1} = ...
                    KerLow;

                PropertyTrace.Kernels{k,session,2} = ...
                    KerHigh;


                PredOptsSession = PredOpts;


                if session == 1

                    PredOptsSession.Covariate = ...
                        PredOpts.Covariate_REST1;

                else

                    PredOptsSession.Covariate = ...
                        PredOpts.Covariate_REST2;
                end


                PredLow = ...
                    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                    KerLow,B,PredOptsSession);

                PredHigh = ...
                    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                    KerHigh,B,PredOptsSession);


                Results.R2(k,:,:,session,1) = ...
                    reshape(PredLow.R2, ...
                    1,NumOuter,NumFactors);

                Results.R2_Cova(k,:,:,session,1) = ...
                    reshape(PredLow.R2_Cova, ...
                    1,NumOuter,NumFactors);

                Results.LambdaOpt(k,:,:,session,1) = ...
                    reshape(PredLow.LambdaOpt, ...
                    1,NumOuter,NumFactors);


                Results.R2(k,:,:,session,2) = ...
                    reshape(PredHigh.R2, ...
                    1,NumOuter,NumFactors);

                Results.R2_Cova(k,:,:,session,2) = ...
                    reshape(PredHigh.R2_Cova, ...
                    1,NumOuter,NumFactors);

                Results.LambdaOpt(k,:,:,session,2) = ...
                    reshape(PredHigh.LambdaOpt, ...
                    1,NumOuter,NumFactors);
            end


            Results.Runtime(k) = toc(CutoffTimer);


            fprintf(['Historical %s, K = %d: ' ...
                '%.2f seconds\n'], ...
                prop_name,K,Results.Runtime(k));
        end



        %% 2.4. Historical property completion

        Results_Property.(prop_name) = Results;

        Trace.Properties.(prop_name) = PropertyTrace;
    end
end