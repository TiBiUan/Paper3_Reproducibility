% Validate_Layer1
%
% Description:
%   Integration validation of the migrated Paper 3
%   Layer 1 production script.
%
%   Compares intermediate and final numerical results
%   against the historical computational workflow
%   across four Lausanne 2018 scales and both coverage options.
%
%   The historical reference uses the original
%   normalized Laplacian, harmonic computation,
%   rectangular filtering and KRR implementations,
%   together with inline Pearson kernel computation.
%
%   Additional tests assess cross-scale consistency,
%   checkpoint recovery and rejection of incompatible
%   checkpoints.
%
% Notes:
%   - Uses 60 empirical participants.
%   - Includes four cortical and four complete parcellations.
%   - Uses five common spectral fractions.
%   - Both workflows use identical consolidated
%     inputs and family-aware prediction partitions.
%   - Native numerical precision is preserved.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Historical reference features are compared
%     immediately to limit memory requirements.
%   - Temporary output files are isolated from
%     production scientific results.
%
% Dependencies:
%   Script_Layer1
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian_Original
%   GSPTB_ComputeSortedHarmonics_Original
%   GSPTB_ComputeFilteredFC_Original
%   GSPTB_ComputeFilteredFC
%   GSPTB_KernelRidgeRegression_MultiTarget_Original
%
% See also:
%   Validate_Layer2
%   Validate_Layer6
%   Validate_Layer7



%% 1. Validation initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RepositoryRoot = fileparts( ...
    fileparts(mfilename('fullpath')));

ScriptFile = fullfile( ...
    RepositoryRoot,'scripts','Script_Layer1.m');

assert(isfile(ScriptFile), ...
    'Could not locate Script_Layer1.m.');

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

TraceFilename = 'Layer1_ValidationTrace.mat';



%% 2. Reduced-cohort configuration


%% 2.1. Shared analysis settings

BaseCfg = GSPTB_Paper3Config();

BaseCfg.Atlas.IsCortexOnly = true;

BaseCfg.Atlas.RegionIndices = [];

BaseCfg.Data.ToLoad = round(linspace(1,875,60));

BaseCfg.Prediction.NumOuterSplits = 5;

BaseCfg.Prediction.NumInnerFolds = 3;

BaseCfg.Prediction.Lambda = logspace(-4,4,25);

SpectralFractions = [0.025,0.25,0.5,0.75,1];

NumK = numel(SpectralFractions);

NumOuter = BaseCfg.Prediction.NumOuterSplits;

NumInner = BaseCfg.Prediction.NumInnerFolds;

NumFactors = numel(BaseCfg.Behavior.Names);

NumSessions = 2;

NumDirections = 2;



%% 2.2. Independent historical atlas definitions

ScaleIndices = 1:8;

AtlasScales = [1:4,1:4];

Coverage = [true(1,4),false(1,4)];

ScaleNames = {'Scale1','Scale2','Scale3','Scale4', ...
    'Scale1_WithSC','Scale2_WithSC', ...
    'Scale3_WithSC','Scale4_WithSC'};

NumScales = numel(ScaleIndices);

ExpectedNumRegions = [68,114,216,446,126,172,274,504];

ExpectedCorticalIndices = { ...
    [1:34,62:95], ...
    [1:57,85:141], ...
    [1:108,136:243], ...
    [1:223,251:473], ...
    1:126,1:172,1:274,1:504};

ExpectedKValues = { ...
    [2,17,34,51,68], ...
    [3,29,57,86,114], ...
    [5,54,108,162,216], ...
    [11,112,223,335,446], ...
    [3,32,63,95,126], ...
    [4,43,86,129,172], ...
    [7,69,137,206,274], ...
    [13,126,252,378,504]};

PropertyIndex = 3;

FactorNames = {'MentalHealth','Cognition', ...
    'ProcessingSpeed','SubstanceUse'};

assert(isequal(BaseCfg.Behavior.Names,FactorNames));


%% 2.3. Family-aware reduced-cohort partitions

% Initialize the shared prediction partitions using
% the reference cortical parcellation.
Cfg = BaseCfg;

Cfg.Atlas.Scale = 3;

[~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

Data = GSPTB_LoadPaper3Data(Cfg,Root);

S = Data.NumSubjects;

assert(S == 60);

Splits = CreateReducedSplits( ...
    Data.FamilyKernel,NumOuter,NumInner);

ReferenceSubjectIndices = Data.SubjectIndices;

ReferenceFamilyKernel = Data.FamilyKernel;

ReferenceB = [Data.FactorScores.MentalHealth, ...
              Data.FactorScores.Cognition, ...
              Data.FactorScores.ProcessingSpeed, ...
              Data.FactorScores.SubstanceUse];

FD = Data.FramewiseDisplacement;

ReferenceFD_REST1 = reshape( ...
    mean(FD(:,:,1:2),[1 3],'omitnan'),[],1);

ReferenceFD_REST2 = reshape( ...
    mean(FD(:,:,3:4),[1 3],'omitnan'),[],1);

clear Data FD Cfg;


%% 2.4. Validation summary

fprintf('\nLayer 1 integration validation\n');

fprintf('Participants: %d\n',S);

fprintf('Parcellation scales: %d\n',NumScales);

fprintf('Spectral fractions: ');

fprintf('%.3f ',SpectralFractions);

fprintf('\n');

fprintf('Outer splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',NumInner);

fprintf('Regularization values: %d\n', ...
    numel(BaseCfg.Prediction.Lambda));

fprintf('\nNative FD covariate precision:\n');

fprintf('REST1: %s\n',class(ReferenceFD_REST1));

fprintf('REST2: %s\n',class(ReferenceFD_REST2));



%% 3. Execute the migrated production script

ExecutionOpts = struct();

ExecutionOpts.Root = Root;

ExecutionOpts.DataDirSave = ProductionDirectory;

ExecutionOpts.ValidationMode = true;

ExecutionOpts.Resume = false;

ExecutionOpts.ToLoad = BaseCfg.Data.ToLoad;

ExecutionOpts.SpectralFractions = SpectralFractions;

ExecutionOpts.NumOuterSplits = NumOuter;

ExecutionOpts.NumInnerFolds = NumInner;

ExecutionOpts.Lambda = BaseCfg.Prediction.Lambda;

ExecutionOpts.Splits = Splits;

ExecutionOpts.ScaleIndices = 1:4;

ExecutionOpts.IsCortexOnly = [true,false];


fprintf('\nExecuting migrated Layer 1 script...\n');


ProductionTimer = tic;


RunProductionScript(ScriptFile,ExecutionOpts);


ProductionTime = toc(ProductionTimer);


fprintf('Migrated workflow completed: %.2f seconds\n', ...
    ProductionTime);



%% 3.1. Load scientific result archives

Migrated = struct();

ResultFiles = cell(NumScales,1);


for scale = ScaleIndices

    ScaleName = ScaleNames{scale};


    ResultFiles{scale} = fullfile( ...
        ProductionDirectory, ...
        ['Paper3_',ScaleNames{scale},'.mat']);


    assert(isfile(ResultFiles{scale}), ...
        'Missing result archive: %s.',ScaleName);


    Migrated.(ScaleName) = load(ResultFiles{scale});
end



%% 3.2. Load validation intermediates

TraceFile = fullfile( ...
    ProductionDirectory,TraceFilename);


assert(isfile(TraceFile));


TraceData = load(TraceFile,'ValidationTrace');

MigratedTrace = TraceData.ValidationTrace;


clear TraceData;



%% 4. Shared initialization validation


%% 4.1. Test 1 - Participant and prediction settings

assert(isequal( ...
    MigratedTrace.ScaleIndices,1:4));

assert(isequal( ...
    MigratedTrace.SpectralFractions,SpectralFractions));

assert(MigratedTrace.PropertyIndex == PropertyIndex);

assert(isequal(MigratedTrace.IsCortexOnly,[true,false]));


ReferencePredOpts = Migrated.Scale1.PredOpts;


for scale = ScaleIndices

    ScaleName = ScaleNames{scale};


    CurrentTrace = MigratedTrace.Scales.(ScaleName);

    CurrentPredOpts = Migrated.(ScaleName).PredOpts;


    CompareExact( ...
        ReferenceSubjectIndices, ...
        CurrentTrace.SubjectIndices, ...
        'Participant identifiers');


    CompareExact( ...
        double(ReferenceB),CurrentTrace.B, ...
        'Behavioral targets');


    CompareExact( ...
        ReferenceFamilyKernel, ...
        CurrentTrace.FamilyKernel, ...
        'Family kernel');


    CompareExact( ...
        ReferenceFD_REST1, ...
        CurrentTrace.Covariate_REST1, ...
        'REST1 FD covariates');


    CompareExact( ...
        ReferenceFD_REST2, ...
        CurrentTrace.Covariate_REST2, ...
        'REST2 FD covariates');


    assert(isequaln(CurrentTrace.Splits,Splits));

    assert(isequaln(CurrentPredOpts.Splits,Splits));

    assert(isequaln(CurrentPredOpts,ReferencePredOpts));


    assert(CurrentPredOpts.NumOuterSplits == NumOuter);

    assert(CurrentPredOpts.NumInnerFolds == NumInner);

    assert(CurrentPredOpts.LeftOutFraction == ...
        BaseCfg.Prediction.LeftOutFraction);

    assert(isequaln(CurrentPredOpts.Lambda, ...
        BaseCfg.Prediction.Lambda));


    assert(~CurrentPredOpts.IncludeIntercept);
end


TestsPassed = TestsPassed+1;

fprintf('Test 1: Shared initialization -- PASS\n');



%% 4.2. Test 2 - Geometry and spectral sampling

GeometryCount = 0;

SpectralCutoffCount = 0;

MaximumFractionErrors = zeros(NumScales,1);


for scale = ScaleIndices

    ScaleName = ScaleNames{scale};


    Current = Migrated.(ScaleName);

    CurrentTrace = MigratedTrace.Scales.(ScaleName);

    CurrentResults = Current.Results;

    CurrentCfg = Current.Cfg;


    R = ExpectedNumRegions(scale);

    KValues = ExpectedKValues{scale};


    assert(CurrentCfg.Atlas.Scale == AtlasScales(scale));

    assert(CurrentCfg.Atlas.IsCortexOnly == Coverage(scale));

    assert(CurrentCfg.Atlas.NumRegions == R);

    assert(CurrentTrace.NumRegions == R);

    assert(CurrentResults.NumRegions == R);


    assert(isequal( ...
        CurrentCfg.Atlas.RegionIndices(:), ...
        ExpectedCorticalIndices{scale}(:)));


    assert(isequal( ...
        CurrentTrace.RegionIndices(:), ...
        ExpectedCorticalIndices{scale}(:)));


    assert(isequal(CurrentTrace.KValues,KValues));

    assert(isequal(CurrentResults.KValues,KValues));

    assert(isequal(CurrentCfg.Filtering.KValues,KValues));


    assert(isequal( ...
        CurrentCfg.Filtering.SpectralFractions, ...
        SpectralFractions));


    assert(isequal( ...
        CurrentResults.TargetSpectralFractions, ...
        SpectralFractions));


    assert(isequal( ...
        CurrentTrace.TargetSpectralFractions, ...
        SpectralFractions));


    CompareExact( ...
        KValues/R, ...
        CurrentResults.ActualSpectralFractions, ...
        'Actual spectral fractions');


    CompareExact( ...
        KValues/R, ...
        CurrentTrace.ActualSpectralFractions, ...
        'Traced actual spectral fractions');


    assert(numel(unique(KValues)) == NumK);

    assert(all(KValues >= 1 & KValues <= R));

    assert(KValues(end) == R);


    MaximumFractionErrors(scale) = max(abs( ...
        KValues/R-SpectralFractions));


    assert(MaximumFractionErrors(scale) ...
        <= 0.5/R+Tolerance);


    GeometryCount = GeometryCount+1;

    SpectralCutoffCount = SpectralCutoffCount+NumK;
end


assert(GeometryCount == NumScales);

assert(SpectralCutoffCount == NumScales*NumK);


TestsPassed = TestsPassed+1;

fprintf('Test 2: Geometry and spectral sampling -- PASS\n');


clear Current CurrentTrace CurrentResults CurrentCfg;



%% 5. Historical reference comparisons


%% 5.1. Initialize comparison statistics

StructuralCounts = zeros(NumScales,1);

StructuralMaxErrors = zeros(NumScales,1);


LaplacianCounts = zeros(NumScales,1);

LaplacianMaxErrors = zeros(NumScales,1);

LaplacianSymmetryErrors = zeros(NumScales,1);


HarmonicCounts = zeros(NumScales,1);

HarmonicMaxErrors = zeros(NumScales,1);


EigenvalueCounts = zeros(NumScales,1);

EigenvalueMaxErrors = zeros(NumScales,1);


OrthogonalityErrors = zeros(NumScales,1);

EigenResidualErrors = zeros(NumScales,1);

MinimumEigenvalues = inf(NumScales,1);

MaximumEigenvalues = -inf(NumScales,1);


PairedFCCounts = zeros(NumScales,1);

IndividualFCCounts = zeros(NumScales,1);

IndividualFCMaxErrors = zeros(NumScales,1);


FeatureCounts = zeros(NumScales,1);

FeatureMaxErrors = zeros(NumScales,1);


KernelCounts = zeros(NumScales,1);

KernelMaxErrors = zeros(NumScales,1);

KernelSymmetryErrors = zeros(NumScales,1);

KernelDiagonalErrors = zeros(NumScales,1);

MinimumKernelEigenvalues = inf(NumScales,1);


PredictionFields = {'R2','R2_Cova','LambdaOpt'};

NumPredictionFields = numel(PredictionFields);


PredictionCounts = zeros( ...
    NumScales,NumPredictionFields);

PredictionExactCounts = zeros( ...
    NumScales,NumPredictionFields);

PredictionMaxErrors = zeros( ...
    NumScales,NumPredictionFields);


TerminalDirectionCounts = zeros(NumScales,1);

TerminalFCCounts = zeros(NumScales,1);


HistoricalTimes = zeros(NumScales,1);


HistoricalResults = struct();


ExpectedDimensions = [ ...
    NumK,NumOuter,NumFactors, ...
    NumSessions,NumDirections];



%% 5.2. Scale-specific historical reference

for scale = ScaleIndices

    HistoricalTimer = tic;


    ScaleName = ScaleNames{scale};


    fprintf('\n========================================\n');

    fprintf('Historical reference: Lausanne scale %d\n', ...
        scale);

    fprintf('========================================\n');


    CurrentTrace = MigratedTrace.Scales.(ScaleName);

    CurrentResults = Migrated.(ScaleName).Results;



    %% 5.2.1. Historical scale configuration

    Cfg = BaseCfg;

    Cfg.Atlas.Scale = AtlasScales(scale);

    Cfg.Atlas.IsCortexOnly = Coverage(scale);

    Cfg.Atlas.RegionIndices = [];


    [~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);


    R = ExpectedNumRegions(scale);


    assert(Cfg.Atlas.NumRegions == R);

    assert(isequal( ...
        Cfg.Atlas.RegionIndices(:), ...
        ExpectedCorticalIndices{scale}(:)));


    % Historical spectral sampling expressions.
    KValues = round(SpectralFractions*R);

    KValues = max(KValues,1);


    assert(isequal(KValues,ExpectedKValues{scale}));


    Cfg.Filtering.SpectralFractions = ...
        SpectralFractions;

    Cfg.Filtering.KValues = KValues;


    Data = GSPTB_LoadPaper3Data(Cfg,Root);


    assert(Data.NumSubjects == S);

    assert(isequal( ...
        Data.SubjectIndices,ReferenceSubjectIndices));



    %% 5.2.2. Historical prediction settings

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


    % Preserve historical behavioral concatenation.
    B = [Data.FactorScores.MentalHealth, ...
         Data.FactorScores.Cognition, ...
         Data.FactorScores.ProcessingSpeed, ...
         Data.FactorScores.SubstanceUse];


    CompareExact(double(B),CurrentTrace.B, ...
        'Historical behavioral targets');


    CompareExact( ...
        PredOpts.Covariate_REST1, ...
        CurrentTrace.Covariate_REST1, ...
        'Historical REST1 FD covariates');


    CompareExact( ...
        PredOpts.Covariate_REST2, ...
        CurrentTrace.Covariate_REST2, ...
        'Historical REST2 FD covariates');


    assert(isequaln( ...
        PredOpts,rmfield(ReferencePredOpts, ...
        'IncludeIntercept')));



    %% 5.2.3. Historical structural connectivity

    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyIndex);


    fprintf('Structural precision: %s\n',class(Adj{1}));


    for s = 1:S

        Error = CompareExact( ...
            Adj{s},CurrentTrace.Adj{s}, ...
            'Structural connectivity');


        StructuralMaxErrors(scale) = max( ...
            StructuralMaxErrors(scale),Error);


        StructuralCounts(scale) = ...
            StructuralCounts(scale)+1;
    end



    %% 5.2.4. Historical Laplacians and harmonics

    U = cell(S,1);

    Lambda = cell(S,1);


    for s = 1:S

        L = GSPTB_ComputeNormalizedLaplacian_Original( ...
            Adj{s});


        Error = CompareExact( ...
            L,CurrentTrace.L{s}, ...
            'Normalized graph Laplacian');


        LaplacianMaxErrors(scale) = max( ...
            LaplacianMaxErrors(scale),Error);


        LaplacianCounts(scale) = ...
            LaplacianCounts(scale)+1;


        [U{s},Lambda{s}] = ...
            GSPTB_ComputeSortedHarmonics_Original(L);


        Error = CompareExact( ...
            U{s},CurrentTrace.U{s}, ...
            'Individualized harmonic basis');


        HarmonicMaxErrors(scale) = max( ...
            HarmonicMaxErrors(scale),Error);


        HarmonicCounts(scale) = ...
            HarmonicCounts(scale)+1;


        Error = CompareExact( ...
            Lambda{s},CurrentTrace.Lambda{s}, ...
            'Ordered eigenvalues');


        EigenvalueMaxErrors(scale) = max( ...
            EigenvalueMaxErrors(scale),Error);


        EigenvalueCounts(scale) = ...
            EigenvalueCounts(scale)+1;


        % Independently assess the migrated
        % eigendecomposition.
        CurrentL = double(CurrentTrace.L{s});

        CurrentU = double(CurrentTrace.U{s});

        CurrentLambda = double(CurrentTrace.Lambda{s});


        SymmetryError = max(abs( ...
            CurrentL-CurrentL'),[],'all');


        LaplacianSymmetryErrors(scale) = max( ...
            LaplacianSymmetryErrors(scale), ...
            SymmetryError);


        CurrentL = (CurrentL+CurrentL')/2;


        OrthogonalityError = norm( ...
            CurrentU'*CurrentU-eye(R),'fro')/sqrt(R);


        EigenResidual = norm( ...
            CurrentL*CurrentU- ...
            CurrentU.*CurrentLambda','fro') / ...
            max(1,norm(CurrentL,'fro'));


        OrthogonalityErrors(scale) = max( ...
            OrthogonalityErrors(scale), ...
            OrthogonalityError);


        EigenResidualErrors(scale) = max( ...
            EigenResidualErrors(scale),EigenResidual);


        MinimumEigenvalues(scale) = min( ...
            MinimumEigenvalues(scale),min(CurrentLambda));


        MaximumEigenvalues(scale) = max( ...
            MaximumEigenvalues(scale),max(CurrentLambda));


        if isa(CurrentTrace.U{s},'single')

            HarmonicTolerance = 1e-5;

        else

            HarmonicTolerance = 1e-10;
        end


        assert(all(diff(CurrentLambda) >= 0));

        assert(OrthogonalityError <= HarmonicTolerance);

        assert(EigenResidual <= HarmonicTolerance);

        assert(min(CurrentLambda) >= -HarmonicTolerance);

        assert(max(CurrentLambda) <= 2+HarmonicTolerance);
    end


    fprintf('Harmonic precision: %s\n',class(U{1}));


    clear Adj L CurrentL CurrentU CurrentLambda;



    %% 5.2.5. Historical result initialization

    Mask = triu(true(R),1);

    NumEdges = nnz(Mask);


    Results = struct();

    Results.Scale = AtlasScales(scale);

    Results.NumRegions = R;

    Results.KValues = KValues;

    Results.TargetSpectralFractions = ...
        SpectralFractions;

    Results.ActualSpectralFractions = KValues/R;

    Results.FactorNames = FactorNames;

    Results.SubjectIndices = Data.SubjectIndices;


    Results.R2 = nan(ExpectedDimensions);

    Results.R2_Cova = nan(ExpectedDimensions);

    Results.LambdaOpt = nan(ExpectedDimensions);


    Results.Runtime = nan(NumK,1);



    %% 5.2.6. Historical spectral cutoff loop

    for k = 1:NumK

        K = KValues(k);

        CutoffTimer = tic;



        %% 5.2.6.1. Historical feature allocation

        FC_Low = cell(1,NumSessions);

        FC_High = cell(1,NumSessions);


        for session = 1:NumSessions

            FC_Low{session} = ...
                zeros(S,NumEdges,'single');

            FC_High{session} = ...
                zeros(S,NumEdges,'single');
        end



        %% 5.2.6.2. Individual filtered FC comparison

        for s = 1:S

            HistoricalU = U{s};

            MigratedU = CurrentTrace.U{s};


            for session = 1:NumSessions

                if session == 1

                    X = Data.X_REST1{s};

                else

                    X = Data.X_REST2{s};
                end


                FD = FDAll(:,s, ...
                    (session-1)*2+(1:2));


                % Historical rectangular filtering.
                [FL,FH] = ...
                    GSPTB_ComputeFilteredFC_Original( ...
                    HistoricalU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);


                % Recompute the revised individual FC
                % matrices for direct comparison.
                [FL_New,FH_New] = ...
                    GSPTB_ComputeFilteredFC( ...
                    MigratedU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);


                ErrorLow = CompareExact( ...
                    FL,FL_New,'Individual low-pass FC');


                ErrorHigh = CompareExact( ...
                    FH,FH_New,'Individual high-pass FC');


                IndividualFCMaxErrors(scale) = max( ...
                    [IndividualFCMaxErrors(scale), ...
                    ErrorLow,ErrorHigh]);


                PairedFCCounts(scale) = ...
                    PairedFCCounts(scale)+1;


                IndividualFCCounts(scale) = ...
                    IndividualFCCounts(scale)+2;


                assert(all(isfinite(FL(:))));

                assert(all(isfinite(FH(:))));


                % Preserve historical implicit
                % conversion to single precision.
                FC_Low{session}(s,:) = FL(Mask);

                FC_High{session}(s,:) = FH(Mask);


                if K == R

                    CompareExact( ...
                        FL_New,FH_New, ...
                        'Terminal full-spectrum FC');


                    TerminalFCCounts(scale) = ...
                        TerminalFCCounts(scale)+1;
                end
            end
        end



        %% 5.2.6.3. Cohort-level FC feature comparison

        HistoricalFC = [FC_Low(:),FC_High(:)];


        for session = 1:NumSessions

            for direction = 1:NumDirections

                CurrentFC = CurrentTrace.Features{k}{ ...
                    session,direction};


                assert(isequal( ...
                    size(CurrentFC),[S,NumEdges]));

                assert(isa(CurrentFC,'single'));


                Error = CompareExact( ...
                    HistoricalFC{session,direction}, ...
                    CurrentFC, ...
                    'Cohort-level FC features');


                FeatureMaxErrors(scale) = max( ...
                    FeatureMaxErrors(scale),Error);


                FeatureCounts(scale) = ...
                    FeatureCounts(scale)+1;
            end


            if K == R

                CompareExact( ...
                    CurrentTrace.Features{k}{session,1}, ...
                    CurrentTrace.Features{k}{session,2}, ...
                    'Terminal full-spectrum features');
            end
        end



        %% 5.2.6.4. Historical kernels and prediction

        for session = 1:NumSessions

            PredOptsSession = PredOpts;


            if session == 1

                PredOptsSession.Covariate = ...
                    PredOpts.Covariate_REST1;

            else

                PredOptsSession.Covariate = ...
                    PredOpts.Covariate_REST2;
            end


            for direction = 1:NumDirections

                % Historical Pearson kernel.
                Ker = corr(double( ...
                    HistoricalFC{session,direction}'));


                assert(all(isfinite(Ker(:))));


                CurrentKer = CurrentTrace.Kernels{ ...
                    k,session,direction};


                assert(isequal(size(CurrentKer),[S,S]));


                Error = CompareExact( ...
                    Ker,CurrentKer, ...
                    'Subject similarity kernel');


                KernelMaxErrors(scale) = max( ...
                    KernelMaxErrors(scale),Error);


                KernelCounts(scale) = ...
                    KernelCounts(scale)+1;


                SymmetryError = max(abs( ...
                    CurrentKer-CurrentKer'),[],'all');


                DiagonalError = max(abs( ...
                    diag(CurrentKer)-1));


                Eigenvalues = eig( ...
                    (CurrentKer+CurrentKer')/2);


                KernelSymmetryErrors(scale) = max( ...
                    KernelSymmetryErrors(scale), ...
                    SymmetryError);


                KernelDiagonalErrors(scale) = max( ...
                    KernelDiagonalErrors(scale), ...
                    DiagonalError);


                MinimumKernelEigenvalues(scale) = min( ...
                    MinimumKernelEigenvalues(scale), ...
                    min(Eigenvalues));


                assert(SymmetryError <= Tolerance);

                assert(DiagonalError <= Tolerance);

                assert(min(Eigenvalues) >= -1e-10);


                % Original nested KRR implementation.
                Pred = ...
                    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                    Ker,B,PredOptsSession);


                Results.R2(k,:,:,session,direction) = ...
                    reshape(Pred.R2, ...
                    1,NumOuter,NumFactors);


                Results.R2_Cova(k,:,:,session,direction) = ...
                    reshape(Pred.R2_Cova, ...
                    1,NumOuter,NumFactors);


                Results.LambdaOpt(k,:,:,session,direction) = ...
                    reshape(Pred.LambdaOpt, ...
                    1,NumOuter,NumFactors);
            end


            if K == R

                CompareExact( ...
                    CurrentTrace.Kernels{k,session,1}, ...
                    CurrentTrace.Kernels{k,session,2}, ...
                    'Terminal full-spectrum kernels');
            end
        end


        Results.Runtime(k) = toc(CutoffTimer);


        fprintf(['Scale %d, K = %d/%d: ' ...
            '%.2f seconds\n'], ...
            scale,K,R,Results.Runtime(k));


        % Historical features are not retained after
        % the corresponding comparisons.
        clear FC_Low FC_High HistoricalFC CurrentFC;
        clear FL FH FL_New FH_New Ker CurrentKer Pred;
    end



    %% 5.2.7. Final prediction comparisons

    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        HistoricalValue = Results.(Field);

        MigratedValue = CurrentResults.(Field);


        assert(isequal( ...
            size(HistoricalValue),size(MigratedValue)));

        assert(strcmp( ...
            class(HistoricalValue),class(MigratedValue)));


        assert(all(isfinite(HistoricalValue(:))));

        assert(all(isfinite(MigratedValue(:))));


        Difference = abs( ...
            HistoricalValue-MigratedValue);


        PredictionCounts(scale,m) = ...
            numel(Difference);


        PredictionExactCounts(scale,m) = ...
            nnz(Difference == 0);


        PredictionMaxErrors(scale,m) = ...
            max(Difference(:));


        assert(PredictionCounts(scale,m) == ...
            prod(ExpectedDimensions));


        if strcmp(Field,'R2_Cova')

            assert(PredictionMaxErrors(scale,m) ...
                <= Tolerance);

        else

            assert(PredictionMaxErrors(scale,m) == 0);
        end


        fprintf(['%s: exact=%d/%d, ' ...
            'maximum error=%.9g\n'], ...
            Field,PredictionExactCounts(scale,m), ...
            PredictionCounts(scale,m), ...
            PredictionMaxErrors(scale,m));


        % At the terminal cutoff, both directions
        % retain the complete harmonic basis.
        for session = 1:NumSessions

            CompareExact( ...
                MigratedValue(end,:,:,session,1), ...
                MigratedValue(end,:,:,session,2), ...
                'Terminal full-spectrum prediction');


            TerminalDirectionCounts(scale) = ...
                TerminalDirectionCounts(scale)+1;
        end
    end



    %% 5.2.8. Historical scale completion

    HistoricalResults.(ScaleName) = Results;


    HistoricalTimes(scale) = toc(HistoricalTimer);


    fprintf('Historical scale %d completed: %.2f seconds\n', ...
        scale,HistoricalTimes(scale));


    clear Data FDAll U Lambda X FD;
    clear HistoricalU MigratedU;
    clear CurrentTrace CurrentResults;
end



%% 6. Numerical comparison outcomes


%% 6.1. Test 3 - Structural connectivity

assert(all(StructuralCounts == S));

assert(all(StructuralMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 3: Structural connectivity -- PASS\n');



%% 6.2. Test 4 - Normalized Laplacians

assert(all(LaplacianCounts == S));

assert(all(LaplacianMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 4: Normalized Laplacians -- PASS\n');



%% 6.3. Test 5 - Harmonics and eigenvalues

assert(all(HarmonicCounts == S));

assert(all(EigenvalueCounts == S));

assert(all(HarmonicMaxErrors == 0));

assert(all(EigenvalueMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 5: Harmonics and eigenvalues -- PASS\n');



%% 6.4. Test 6 - Individual filtered FC

ExpectedPairedFCCount = S*NumSessions*NumK;


assert(all(PairedFCCounts == ExpectedPairedFCCount));

assert(all(IndividualFCCounts == ...
    ExpectedPairedFCCount*NumDirections));

assert(all(IndividualFCMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 6: Individual filtered FC -- PASS\n');



%% 6.5. Test 7 - Cohort-level FC features

ExpectedFeatureCount = ...
    NumK*NumSessions*NumDirections;


assert(all(FeatureCounts == ExpectedFeatureCount));

assert(all(FeatureMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 7: Cohort-level FC features -- PASS\n');



%% 6.6. Test 8 - Subject similarity kernels

assert(all(KernelCounts == ExpectedFeatureCount));

assert(all(KernelMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 8: Subject similarity kernels -- PASS\n');



%% 6.7. Test 9 - Behavioral prediction

assert(all(PredictionCounts(:) == ...
    prod(ExpectedDimensions)));


assert(all(PredictionMaxErrors(:,1) == 0));

assert(all(PredictionMaxErrors(:,2) <= Tolerance));

assert(all(PredictionMaxErrors(:,3) == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 9: Behavioral prediction -- PASS\n');



%% 6.8. Test 10 - Terminal consistency and storage

assert(all(TerminalFCCounts == S*NumSessions));

assert(all(TerminalDirectionCounts == ...
    NumSessions*NumPredictionFields));


MetadataFields = { ...
    'Scale', ...
    'NumRegions', ...
    'KValues', ...
    'TargetSpectralFractions', ...
    'ActualSpectralFractions', ...
    'FactorNames', ...
    'SubjectIndices'};


MetadataCount = 0;


for scale = ScaleIndices

    ScaleName = ScaleNames{scale};


    Current = Migrated.(ScaleName);

    CurrentResults = Current.Results;

    Historical = HistoricalResults.(ScaleName);


    for m = 1:numel(MetadataFields)

        Field = MetadataFields{m};


        assert(isequaln( ...
            Historical.(Field),CurrentResults.(Field)), ...
            'Metadata mismatch: scale %d, %s.', ...
            scale,Field);


        MetadataCount = MetadataCount+1;
    end


    for m = 1:NumPredictionFields

        assert(isequal( ...
            size(CurrentResults.(PredictionFields{m})), ...
            ExpectedDimensions));
    end


    assert(islogical(CurrentResults.Completed));

    assert(isequal( ...
        size(CurrentResults.Completed),[NumK,1]));

    assert(all(CurrentResults.Completed));


    assert(isequal( ...
        size(CurrentResults.Runtime),[NumK,1]));

    assert(all(isfinite(CurrentResults.Runtime)));

    assert(all(CurrentResults.Runtime >= 0));


    % Independently reconstruct the configuration
    % expected in the scale-specific archive.
    ExpectedCfg = BaseCfg;

    ExpectedCfg.Atlas.Scale = AtlasScales(scale);

    ExpectedCfg.Atlas.IsCortexOnly = Coverage(scale);

    ExpectedCfg.Atlas.RegionIndices = [];


    [~,ExpectedCfg] = ...
        GSPTB_LoadGeometry(ExpectedCfg,Root);


    ExpectedCfg.Filtering.SpectralFractions = ...
        SpectralFractions;

    ExpectedCfg.Filtering.KValues = ...
        ExpectedKValues{scale};


    assert(isequaln(Current.Cfg,ExpectedCfg));

    assert(isequaln(Current.PredOpts,ReferencePredOpts));


    Variables = whos('-file',ResultFiles{scale});


    assert(isequal( ...
        sort({Variables.name}), ...
        sort({'Results','PredOpts','Cfg'})));
end


TraceVariables = whos('-file',TraceFile);


assert(isequal( ...
    {TraceVariables.name},{'ValidationTrace'}));


ScientificFiles = dir(fullfile( ...
    ProductionDirectory,'Paper3_Scale*.mat'));


assert(numel(ScientificFiles) == NumScales);

assert(MetadataCount == ...
    NumScales*numel(MetadataFields));


TestsPassed = TestsPassed+1;

fprintf('Test 10: Terminal consistency and storage -- PASS\n');



%% 7. Checkpoint recovery validation


%% 7.1. Test 11 - Recover an incomplete execution

fprintf('\nTesting checkpoint recovery...\n');


% Simulate the following interrupted execution:
%
%   All cortical scales and complete-atlas scales 1-2: complete
%   Complete-atlas scale 3: first 3 cutoffs complete
%   Complete-atlas scale 4: not started


NumCompletedScales = 6;

PartialScale = 7;

NumCompletedCutoffs = 3;


Remaining = NumCompletedCutoffs+1:NumK;


for scale = 1:NumCompletedScales

    copyfile(ResultFiles{scale},ResumeDirectory);
end


PartialScaleName = ScaleNames{PartialScale};

Checkpoint = Migrated.(PartialScaleName);


Checkpoint.Results.Completed(Remaining) = false;

Checkpoint.Results.Runtime(Remaining) = NaN;


for m = 1:NumPredictionFields

    Field = PredictionFields{m};


    Checkpoint.Results.(Field)( ...
        Remaining,:,:,:,:) = NaN;
end


PartialFile = fullfile(ResumeDirectory, ...
    ['Paper3_',ScaleNames{PartialScale},'.mat']);


save(PartialFile,'-struct','Checkpoint','-v7.3');


ResumeOpts = ExecutionOpts;

ResumeOpts.DataDirSave = ResumeDirectory;

ResumeOpts.Resume = true;


ResumeTimer = tic;


RunProductionScript(ScriptFile,ResumeOpts);


ResumeTime = toc(ResumeTimer);



%% 7.1.1. Recovered scientific results

Recovered = struct();

RecoveredCounts = zeros(NumScales,1);


for scale = ScaleIndices

    ScaleName = ScaleNames{scale};


    File = fullfile(ResumeDirectory, ...
        ['Paper3_',ScaleNames{scale},'.mat']);


    assert(isfile(File));


    Recovered.(ScaleName) = load(File);


    Current = Recovered.(ScaleName);

    Original = Migrated.(ScaleName);


    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        CompareExact( ...
            Original.Results.(Field), ...
            Current.Results.(Field), ...
            ['Recovered ',ScaleName,' ',Field]);


        RecoveredCounts(scale) = ...
            RecoveredCounts(scale)+ ...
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


    if scale <= NumCompletedScales

        % Previously completed scales must remain
        % entirely unchanged.
        assert(isequaln(Current,Original));


    elseif scale == PartialScale

        % Previously completed cutoffs must retain
        % their original recorded runtimes.
        assert(isequaln( ...
            Current.Results.Runtime(1:NumCompletedCutoffs), ...
            Original.Results.Runtime(1:NumCompletedCutoffs)));
    end
end



%% 7.1.2. Recovered validation intermediates

ResumeTraceFile = fullfile( ...
    ResumeDirectory,TraceFilename);


ResumeTraceData = load( ...
    ResumeTraceFile,'ValidationTrace');

ResumeTrace = ResumeTraceData.ValidationTrace;


clear ResumeTraceData;


for scale = 1:NumCompletedScales

    ScaleName = ScaleNames{scale};


    assert(~isfield(ResumeTrace.Scales,ScaleName));
end


assert(numel(fieldnames(ResumeTrace.Scales)) == ...
    NumScales-NumCompletedScales);


RecoveredKernelCount = 0;


for scale = PartialScale:NumScales

    ScaleName = ScaleNames{scale};


    CurrentTrace = ResumeTrace.Scales.(ScaleName);

    OriginalTrace = MigratedTrace.Scales.(ScaleName);


    if scale == PartialScale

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
            OriginalTrace.Adj{s},CurrentTrace.Adj{s}, ...
            'Recovered structural connectivity');


        CompareExact( ...
            OriginalTrace.L{s},CurrentTrace.L{s}, ...
            'Recovered normalized Laplacian');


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
    (NumScales-PartialScale)*NumK;


assert(RecoveredKernelCount == ...
    ExpectedRecoveredCutoffs* ...
    NumSessions*NumDirections);


clear ResumeTrace CurrentTrace OriginalTrace;



%% 7.1.3. Resumption of completed checkpoints

% No scientific result archive should be changed
% when all eight configurations have already been completed.
RunProductionScript(ScriptFile,ResumeOpts);


for scale = ScaleIndices

    ScaleName = ScaleNames{scale};


    File = fullfile(ResumeDirectory, ...
        ['Paper3_',ScaleNames{scale},'.mat']);


    assert(isequaln( ...
        load(File),Recovered.(ScaleName)));
end


TestsPassed = TestsPassed+1;

fprintf('Test 11: Checkpoint recovery -- PASS\n');


clear Recovered MigratedTrace;



%% 7.2. Test 12 - Reject incompatible checkpoints

fprintf('\nTesting incompatible checkpoints...\n');


InvalidOpts = ExecutionOpts;

InvalidOpts.DataDirSave = InvalidDirectory;

InvalidOpts.Resume = true;


InvalidFile = fullfile( ...
    InvalidDirectory,'Paper3_Scale1.mat');


BaseCheckpoint = Migrated.Scale1;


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



% Case 3: Incompatible parcellation scale.
Invalid = BaseCheckpoint;

Invalid.Results.Scale = 2;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: Scale.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 4: Incompatible number of regions.
Invalid = BaseCheckpoint;

Invalid.Results.NumRegions = 114;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: NumRegions.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 5: Incompatible target spectral fractions.
Invalid = BaseCheckpoint;

Invalid.Results.TargetSpectralFractions(2) = 0.3;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: TargetSpectralFractions.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 6: Incompatible absolute spectral cutoffs.
Invalid = BaseCheckpoint;

Invalid.Results.KValues(2) = ...
    Invalid.Results.KValues(2)+1;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: KValues.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 7: Incompatible result dimensions.
Invalid = BaseCheckpoint;

Invalid.Results.R2 = ...
    Invalid.Results.R2(1:end-1,:,:,:,:);


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Unexpected checkpoint dimensions: R2.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 8: Noncontiguous completion sequence.
Invalid = BaseCheckpoint;

Invalid.Results.Completed(2) = false;


save(InvalidFile,'-struct','Invalid','-v7.3');


AssertRejected( ...
    ScriptFile,InvalidOpts, ...
    'Checkpoint completion sequence is inconsistent.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;



% Case 9: Existing output with resumption disabled.
Invalid = BaseCheckpoint;


save(InvalidFile,'-struct','Invalid','-v7.3');


NoResumeOpts = InvalidOpts;

NoResumeOpts.Resume = false;


AssertRejected( ...
    ScriptFile,NoResumeOpts, ...
    'Output file already exists.');


assert(isequaln(load(InvalidFile),Invalid));


NumRejected = NumRejected+1;


% Case 10: Incompatible anatomical coverage.
Invalid = BaseCheckpoint;

Invalid.Cfg.Atlas.IsCortexOnly = false;

save(InvalidFile,'-struct','Invalid','-v7.3');

AssertRejected(ScriptFile,InvalidOpts, ...
    'Checkpoint configuration differs.');

assert(isequaln(load(InvalidFile),Invalid));

NumRejected = NumRejected+1;

assert(NumRejected == 10);


% Rejection must not generate scientific result
% archives for subsequent parcellation scales.
InvalidFiles = dir(fullfile( ...
    InvalidDirectory,'Paper3_Scale*.mat'));


assert(numel(InvalidFiles) == 1);


TestsPassed = TestsPassed+1;

fprintf('Test 12: Incompatible checkpoints -- PASS\n');



%% 8. Validation summary


%% 8.1. Geometry and spectral sampling

fprintf('\nGeometry and spectral sampling:\n');


fprintf('%-18s %8s %10s %14s\n', ...
    'Scale','Regions','Features','MaxFracError');


for scale = ScaleIndices

    R = ExpectedNumRegions(scale);


    fprintf('%-18s %8d %10d %14.9g\n', ...
        ScaleNames{scale},R,R*(R-1)/2, ...
        MaximumFractionErrors(scale));
end


fprintf('Validated parcellations: %d\n',GeometryCount);

fprintf('Validated spectral cutoffs: %d\n', ...
    SpectralCutoffCount);



%% 8.2. Structural and spectral comparisons

fprintf('\nStructural and spectral comparisons:\n');


fprintf('%-18s %8s %8s %8s %8s\n', ...
    'Scale','Adj','L','U','Lambda');


for scale = ScaleIndices

    fprintf('%-18s %8d %8d %8d %8d\n', ...
        ScaleNames{scale}, ...
        StructuralCounts(scale), ...
        LaplacianCounts(scale), ...
        HarmonicCounts(scale), ...
        EigenvalueCounts(scale));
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



%% 8.3. Spectral numerical diagnostics

fprintf('\nSpectral numerical diagnostics:\n');


fprintf('%-18s %14s %14s %14s\n', ...
    'Scale','Symmetry','Orthogonality','Residual');


for scale = ScaleIndices

    fprintf('%-18s %14.9g %14.9g %14.9g\n', ...
        ScaleNames{scale}, ...
        LaplacianSymmetryErrors(scale), ...
        OrthogonalityErrors(scale), ...
        EigenResidualErrors(scale));
end


fprintf('\nEigenvalue ranges:\n');


for scale = ScaleIndices

    fprintf('%s: [%.9g, %.9g]\n', ...
        ScaleNames{scale}, ...
        MinimumEigenvalues(scale), ...
        MaximumEigenvalues(scale));
end



%% 8.4. Filtered FC comparisons

fprintf('\nFiltered FC comparisons:\n');


fprintf('%-18s %10s %12s %10s\n', ...
    'Scale','Paired','Individual','Features');


for scale = ScaleIndices

    fprintf('%-18s %10d %12d %10d\n', ...
        ScaleNames{scale}, ...
        PairedFCCounts(scale), ...
        IndividualFCCounts(scale), ...
        FeatureCounts(scale));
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



%% 8.5. Kernel comparisons

fprintf('\nKernel comparisons:\n');


fprintf('%-18s %10s %14s\n', ...
    'Scale','Exact','MaxError');


for scale = ScaleIndices

    fprintf('%-18s %10d %14.9g\n', ...
        ScaleNames{scale},KernelCounts(scale), ...
        KernelMaxErrors(scale));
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



%% 8.6. Behavioral prediction comparisons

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



%% 8.7. Terminal consistency and storage

fprintf('\nTerminal consistency and storage:\n');


fprintf('Exact terminal low/high FC checks: %d\n', ...
    sum(TerminalFCCounts));

fprintf('Exact terminal low/high prediction checks: %d\n', ...
    sum(TerminalDirectionCounts));

fprintf('Metadata fields compared: %d\n',MetadataCount);

fprintf('Scientific result archives: %d\n', ...
    numel(ScientificFiles));



%% 8.8. Checkpoint recovery

fprintf('\nCheckpoint recovery summary:\n');


fprintf('Completed scales preserved: %d\n', ...
    NumCompletedScales);

fprintf('Partially completed scales recovered: 1\n');

fprintf('Previously completed cutoffs preserved: %d\n', ...
    NumCompletedCutoffs);

fprintf('Previously unstarted scales completed: %d\n', ...
    NumScales-PartialScale);

fprintf('Recomputed cutoffs: %d\n', ...
    ExpectedRecoveredCutoffs);

fprintf('Recomputed kernels: %d\n', ...
    RecoveredKernelCount);

fprintf('Exact recovered scalar outputs: %d\n', ...
    sum(RecoveredCounts));

fprintf('Incompatible checkpoints rejected: %d/10\n', ...
    NumRejected);

fprintf('Completed checkpoints unchanged: yes\n');

fprintf('Checkpoint recovery time: %.2f seconds\n', ...
    ResumeTime);



%% 8.9. Global validation outcome

assert(TestsPassed == NumTests);


clear Cleanup;


assert(~isfolder(TemporaryDirectory), ...
    'Temporary validation directory was not removed.');


fprintf('\nHistorical reference execution times:\n');


for scale = ScaleIndices

    fprintf('%s: %.2f seconds\n', ...
        ScaleNames{scale},HistoricalTimes(scale));
end


fprintf('\nGlobal integration validation summary:\n');


fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Historical reference time: %.2f seconds\n', ...
    sum(HistoricalTimes));

fprintf('Migrated execution time: %.2f seconds\n', ...
    ProductionTime);

fprintf('Total validation time: %.2f seconds\n', ...
    toc(ValidationTimer));

fprintf('Temporary validation files removed: yes\n');


fprintf('\nLayer 1 integration validation completed.\n');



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

        % Require the intended checkpoint rejection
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