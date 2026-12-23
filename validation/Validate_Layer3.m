% Validate_Layer3
%
% Description:
%   Integration validation of the migrated Paper 3
%   Layer 3 production script.
%
%   Compares population-level and shuffled
%   individualized harmonic workflows against
%   their historical implementations.
%
%   Validation encompasses structural inputs,
%   population connectomes, harmonic bases,
%   shuffled donor assignments, filtered FC,
%   subject similarity kernels, behavioral
%   prediction and checkpoint recovery.
%
% Notes:
%   - Uses 60 empirical participants.
%   - Uses Lausanne scale 3, cortex only.
%   - Includes four population construction methods
%     and shuffled realization 1.
%   - Uses five spectral cutoffs and five outer
%     prediction splits.
%   - Each harmonic configuration is validated
%     separately to limit memory consumption.
%   - Historical numerical precision is preserved.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Temporary validation outputs are isolated
%     from production scientific results.
%
% Dependencies:
%   Script_Layer3
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputePopulationConnectome
%   GSPTB_ComputePopulationAverage_Original
%   GSPTB_ComputePopulationAverageNonZero_Original
%   GSPTB_ComputePopulationConsensusMask_Original
%   GSPTB_ComputeNormalizedLaplacian_Original
%   GSPTB_ComputeSortedHarmonics_Original
%   GSPTB_ComputeFilteredFC_Original
%   GSPTB_ComputeFilteredFC
%   GSPTB_KernelRidgeRegression_MultiTarget_Original
%
% See also:
%   Validate_Layer1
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
    RepositoryRoot,'scripts','Script_Layer3.m');

assert(isfile(ScriptFile), ...
    'Could not locate Script_Layer3.m.');

RequiredFunctions = { ...
    'GSPTB_ComputePopulationAverage_Original', ...
    'GSPTB_ComputePopulationAverageNonZero_Original', ...
    'GSPTB_ComputePopulationConsensusMask_Original', ...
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


TraceFilename = 'Layer3_ValidationTrace.mat';



%% 2. Reduced-cohort configuration


%% 2.1. Analysis settings

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];


Cfg.Data.ToLoad = round(linspace(1,875,60));

Cfg.Prediction.NumOuterSplits = 5;

Cfg.Prediction.NumInnerFolds = 3;

Cfg.Prediction.Lambda = logspace(-4,4,25);


[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);


KValues = [5,54,108,162,216];

Cfg.Filtering.KValues = KValues;


R = Cfg.Atlas.NumRegions;

NumK = numel(KValues);

NumOuter = Cfg.Prediction.NumOuterSplits;

NumInner = Cfg.Prediction.NumInnerFolds;

NumFactors = numel(Cfg.Behavior.Names);

NumSessions = 2;

NumDirections = 2;


assert(R == 216);

assert(isequal(Cfg.Atlas.RegionIndices(:), ...
    [1:108,136:243]'));


PropertyIndex = 3;

nbins = 20;

SeedBase = 271828;

Realization = 1;


dist = Geometry.RegionDistances;

hemiid = Geometry.HemiID;


Mask = triu(true(R),1);

NumEdges = nnz(Mask);



%% 2.2. Functional and behavioral data

Data = GSPTB_LoadPaper3Data(Cfg,Root);


S = Data.NumSubjects;

SubjectIndices = Data.SubjectIndices;


assert(S == 60);


FactorNames = {'MentalHealth','Cognition', ...
    'ProcessingSpeed','SubstanceUse'};


assert(isequal(FactorNames,Cfg.Behavior.Names));


% Historical behavioral concatenation.
B = [Data.FactorScores.MentalHealth, ...
     Data.FactorScores.Cognition, ...
     Data.FactorScores.ProcessingSpeed, ...
     Data.FactorScores.SubstanceUse];


FDAll = Data.FramewiseDisplacement;



%% 2.3. Shared prediction partitions

Splits = CreateReducedSplits( ...
    Data.FamilyKernel,NumOuter,NumInner);


PredOpts = struct();

PredOpts.NumOuterSplits = NumOuter;

PredOpts.NumInnerFolds = NumInner;

PredOpts.LeftOutFraction = ...
    Cfg.Prediction.LeftOutFraction;

PredOpts.Lambda = Cfg.Prediction.Lambda;

PredOpts.FamilyKernel = Data.FamilyKernel;


PredOpts.Covariate_REST1 = reshape( ...
    mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

PredOpts.Covariate_REST2 = reshape( ...
    mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);


PredOpts.Splits = Splits;


ExpectedPredOpts = PredOpts;

ExpectedPredOpts.IncludeIntercept = false;



%% 2.4. Structural connectivity

Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,PropertyIndex);


% Historical population precision convention.
AdjPopulation = cellfun( ...
    @double,Adj,'UniformOutput',false);


fprintf('\nLayer 3 integration validation\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('FC features: %d\n',NumEdges);

fprintf('Spectral cutoffs: ');

fprintf('%d ',KValues);

fprintf('\n');

fprintf('Outer splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',NumInner);

fprintf('Regularization values: %d\n', ...
    numel(PredOpts.Lambda));

fprintf('Native structural precision: %s\n', ...
    class(Adj{1}));



%% 2.5. Harmonic configurations

ConfigurationNames = { ...
    'AllEdges_AllValues', ...
    'AllEdges_NonZeroValues', ...
    'ConsensusEdges_AllValues', ...
    'ConsensusEdges_NonZeroValues', ...
    'ShuffledIndividual_Realization01'};


NumConfigurations = numel(ConfigurationNames);


OutputFilenames = cell(NumConfigurations,1);


for c = 1:4

    OutputFilenames{c} = sprintf( ...
        'Paper3_Population_%s.mat', ...
        ConfigurationNames{c});
end


OutputFilenames{5} = sprintf( ...
    'Paper3_ShuffledIndividual_Realization%02d.mat', ...
    Realization);


PredictionFields = {'R2','R2_Cova','LambdaOpt'};

NumPredictionFields = numel(PredictionFields);


ExpectedDimensions = [ ...
    NumK,NumOuter,NumFactors, ...
    NumSessions,NumDirections];


CompletionDimensions = [NumK,NumOuter];



%% 2.6. Shared execution options

BaseExecutionOpts = struct();

BaseExecutionOpts.Root = Root;

BaseExecutionOpts.ValidationMode = true;

BaseExecutionOpts.Resume = false;

BaseExecutionOpts.ToLoad = Cfg.Data.ToLoad;

BaseExecutionOpts.KValues = KValues;

BaseExecutionOpts.NumOuterSplits = NumOuter;

BaseExecutionOpts.NumInnerFolds = NumInner;

BaseExecutionOpts.Lambda = PredOpts.Lambda;

BaseExecutionOpts.Splits = Splits;



%% 3. Historical individualized harmonic bases

IndividualL = cell(S,1);

IndividualU = cell(S,1);

IndividualLambda = cell(S,1);


for s = 1:S

    IndividualL{s} = ...
        GSPTB_ComputeNormalizedLaplacian_Original( ...
        Adj{s});


    [IndividualU{s},IndividualLambda{s}] = ...
        GSPTB_ComputeSortedHarmonics_Original( ...
        IndividualL{s});
end


fprintf('\nHistorical individualized harmonics prepared.\n');



%% 4. Comparison statistics

InitializationCounts = zeros(NumConfigurations,1);

NativeStructuralCounts = zeros(NumConfigurations,1);

DoubleStructuralCounts = zeros(NumConfigurations,1);


IndividualLCounts = 0;

IndividualUCounts = 0;

IndividualLambdaCounts = 0;


PopulationACounts = zeros(4,1);

PopulationLCounts = zeros(4,1);

PopulationUCounts = zeros(4,1);

PopulationLambdaCounts = zeros(4,1);


PopulationIsolationCounts = zeros(4,1);


PopulationMaxErrors = zeros(4,4);

IndividualMaxErrors = zeros(1,3);


DonorCounts = 0;

DonorSplitCounts = 0;

RNGPreservationCounts = 0;


PairedFCCounts = zeros(NumConfigurations,1);

IndividualFCCounts = zeros(NumConfigurations,1);

IndividualFCMaxErrors = zeros(NumConfigurations,1);


FeatureCounts = zeros(NumConfigurations,1);

FeatureMaxErrors = zeros(NumConfigurations,1);


KernelCounts = zeros(NumConfigurations,1);

KernelMaxErrors = zeros(NumConfigurations,1);

KernelSymmetryErrors = zeros(NumConfigurations,1);

KernelDiagonalErrors = zeros(NumConfigurations,1);

MinimumKernelEigenvalues = inf(NumConfigurations,1);


PredictionCounts = zeros( ...
    NumConfigurations,NumPredictionFields);

PredictionExactCounts = zeros( ...
    NumConfigurations,NumPredictionFields);

PredictionMaxErrors = zeros( ...
    NumConfigurations,NumPredictionFields);


OuterIndexCounts = zeros(NumConfigurations,1);

TerminalFCCounts = zeros(NumConfigurations,1);

TerminalPredictionCounts = zeros(NumConfigurations,1);


StorageCounts = zeros(NumConfigurations,1);

MetadataCounts = zeros(NumConfigurations,1);


ProductionTimes = zeros(NumConfigurations,1);

HistoricalTimes = zeros(NumConfigurations,1);


MigratedResults = cell(NumConfigurations,1);

ConfigurationOptions = cell(NumConfigurations,1);



%% 5. Configuration-specific integration validation

for c = 1:NumConfigurations

    ConfigurationName = ConfigurationNames{c};

    IsPopulation = c <= 4;


    fprintf('\n========================================\n');

    fprintf('Configuration: %s\n',ConfigurationName);

    fprintf('========================================\n');



    %% 5.1. Execute migrated production script

    CurrentDirectory = fullfile( ...
        ProductionDirectory,ConfigurationName);


    mkdir(CurrentDirectory);


    ExecutionOpts = BaseExecutionOpts;

    ExecutionOpts.DataDirSave = CurrentDirectory;


    if IsPopulation

        ExecutionOpts.PopulationMethods = c;

        ExecutionOpts.ShuffledRealizations = [];

    else

        ExecutionOpts.PopulationMethods = [];

        ExecutionOpts.ShuffledRealizations = Realization;
    end


    ConfigurationOptions{c} = ExecutionOpts;


    ProductionTimer = tic;


    RunProductionScript(ScriptFile,ExecutionOpts);


    ProductionTimes(c) = toc(ProductionTimer);



    %% 5.2. Load production outputs

    OutputFile = fullfile( ...
        CurrentDirectory,OutputFilenames{c});

    TraceFile = fullfile( ...
        CurrentDirectory,TraceFilename);


    assert(isfile(OutputFile));

    assert(isfile(TraceFile));


    Current = load(OutputFile);

    CurrentResults = Current.Results;


    TraceData = load(TraceFile,'ValidationTrace');

    Trace = TraceData.ValidationTrace;


    BasisTrace = Trace.Bases.(ConfigurationName);


    clear TraceData;


    MigratedResults{c} = Current;



    %% 5.3. Initialization comparisons

    HistoricalTimer = tic;


    CompareExact( ...
        SubjectIndices,Trace.SubjectIndices, ...
        'Participant identifiers');


    CompareExact( ...
        Data.RegionIndices,Trace.RegionIndices, ...
        'Region indices');


    CompareExact( ...
        double(B),Trace.B, ...
        'Behavioral targets');


    CompareExact( ...
        Data.FamilyKernel,Trace.FamilyKernel, ...
        'Family kernel');


    CompareExact( ...
        PredOpts.Covariate_REST1, ...
        Trace.Covariate_REST1, ...
        'REST1 FD covariates');


    CompareExact( ...
        PredOpts.Covariate_REST2, ...
        Trace.Covariate_REST2, ...
        'REST2 FD covariates');


    CompareExact(dist,Trace.dist, ...
        'Region distances');

    CompareExact(hemiid,Trace.hemiid, ...
        'Hemisphere identifiers');


    assert(isequaln(Trace.Splits,Splits));

    assert(isequaln(Current.PredOpts,ExpectedPredOpts));

    assert(isequaln(Current.Cfg,Cfg));


    assert(isequal(Trace.KValues,KValues));

    assert(Trace.PropertyIndex == PropertyIndex);

    assert(Trace.nbins == nbins);

    assert(Trace.SeedBase == SeedBase);


    assert(numel(Trace.Configurations) == 1);

    assert(strcmp( ...
        Trace.Configurations.Name,ConfigurationName));

    assert(strcmp( ...
        Trace.Configurations.OutputFilename, ...
        OutputFilenames{c}));


    InitializationCounts(c) = ...
        InitializationCounts(c)+1;



    %% 5.4. Structural input comparisons

    for s = 1:S

        CompareExact( ...
            Adj{s},Trace.Adj{s}, ...
            'Native structural connectivity');


        NativeStructuralCounts(c) = ...
            NativeStructuralCounts(c)+1;


        if IsPopulation

            CompareExact( ...
                AdjPopulation{s}, ...
                Trace.AdjPopulation{s}, ...
                'Double-precision structural connectivity');


            DoubleStructuralCounts(c) = ...
                DoubleStructuralCounts(c)+1;
        end
    end


    if ~IsPopulation

        assert(isempty(Trace.AdjPopulation));
    end



    %% 5.5. Individualized harmonic comparisons

    if ~IsPopulation

        for s = 1:S

            ErrorL = CompareExact( ...
                IndividualL{s}, ...
                Trace.IndividualL{s}, ...
                'Individualized Laplacian');


            ErrorU = CompareExact( ...
                IndividualU{s}, ...
                Trace.IndividualU{s}, ...
                'Individualized harmonics');


            ErrorLambda = CompareExact( ...
                IndividualLambda{s}, ...
                Trace.IndividualLambda{s}, ...
                'Individualized eigenvalues');


            IndividualMaxErrors = max( ...
                IndividualMaxErrors, ...
                [ErrorL,ErrorU,ErrorLambda]);


            IndividualLCounts = IndividualLCounts+1;

            IndividualUCounts = IndividualUCounts+1;

            IndividualLambdaCounts = ...
                IndividualLambdaCounts+1;


            ValidateEigendecomposition( ...
                Trace.IndividualL{s}, ...
                Trace.IndividualU{s}, ...
                Trace.IndividualLambda{s});
        end
    end



    %% 5.6. Historical result initialization

    Historical = struct();


    for m = 1:NumPredictionFields

        Historical.(PredictionFields{m}) = ...
            nan(ExpectedDimensions);
    end


    if ~IsPopulation

        Historical.DonorIndex = nan(S,NumOuter);
    end



    %% 5.7. Outer prediction split loop

    for no = 1:NumOuter

        OuterTimer = tic;


        TrainSubjects = Splits.tt{no}(:);

        TestSubjects = Splits.leftout{no}(:);


        assert(isempty(intersect( ...
            TrainSubjects,TestSubjects)));

        assert(isequal(sort( ...
            [TrainSubjects;TestSubjects]),(1:S)'));



        %% 5.7.1. Historical population harmonic basis

        if IsPopulation

            A_Pop = HistoricalPopulationConnectome( ...
                AdjPopulation,TrainSubjects,c, ...
                dist,hemiid,nbins);


            L_Pop = ...
                GSPTB_ComputeNormalizedLaplacian_Original( ...
                A_Pop);


            [U_Pop,Lambda_Pop] = ...
                GSPTB_ComputeSortedHarmonics_Original( ...
                L_Pop);


            ErrorA = CompareExact( ...
                A_Pop,BasisTrace.A{no}, ...
                'Population connectome');


            ErrorL = CompareExact( ...
                L_Pop,BasisTrace.L{no}, ...
                'Population Laplacian');


            ErrorU = CompareExact( ...
                U_Pop,BasisTrace.U{no}, ...
                'Population harmonics');


            ErrorLambda = CompareExact( ...
                Lambda_Pop,BasisTrace.Lambda{no}, ...
                'Population eigenvalues');


            PopulationMaxErrors(c,:) = max( ...
                PopulationMaxErrors(c,:), ...
                [ErrorA,ErrorL,ErrorU,ErrorLambda]);


            PopulationACounts(c) = ...
                PopulationACounts(c)+1;

            PopulationLCounts(c) = ...
                PopulationLCounts(c)+1;

            PopulationUCounts(c) = ...
                PopulationUCounts(c)+1;

            PopulationLambdaCounts(c) = ...
                PopulationLambdaCounts(c)+1;


            ValidateEigendecomposition( ...
                BasisTrace.L{no}, ...
                BasisTrace.U{no}, ...
                BasisTrace.Lambda{no});



            %% 5.7.2. Population training-set isolation

            % Alter only the outer test structural
            % matrices. The resulting population
            % connectome must remain unchanged.
            ModifiedAdj = AdjPopulation;


            for s = TestSubjects'

                ModifiedAdj{s} = ...
                    10*ModifiedAdj{s};
            end


            ModifiedPopulation = ...
                GSPTB_ComputePopulationConnectome( ...
                ModifiedAdj,TrainSubjects,c, ...
                dist,hemiid,nbins);


            CompareExact( ...
                BasisTrace.A{no}, ...
                ModifiedPopulation, ...
                'Outer test structural isolation');


            PopulationIsolationCounts(c) = ...
                PopulationIsolationCounts(c)+1;


            clear ModifiedAdj ModifiedPopulation;



        %% 5.7.3. Historical shuffled donor assignments

        else

            GlobalRNGBefore = rng;


            stream = RandStream('mt19937ar','Seed', ...
                SeedBase+(Realization-1)*NumOuter+no);


            donor = nan(S,1);


            donor(TrainSubjects) = ...
                HistoricalDerangeGroup( ...
                TrainSubjects,stream);


            donor(TestSubjects) = ...
                HistoricalDerangeGroup( ...
                TestSubjects,stream);


            GlobalRNGAfter = rng;


            assert(isequaln( ...
                GlobalRNGBefore,GlobalRNGAfter));


            RNGPreservationCounts = ...
                RNGPreservationCounts+1;


            assert(all(isfinite(donor)));

            assert(all(donor ~= (1:S)'));


            assert(isequal( ...
                sort(donor(TrainSubjects)), ...
                sort(TrainSubjects)));


            assert(isequal( ...
                sort(donor(TestSubjects)), ...
                sort(TestSubjects)));


            CompareExact( ...
                donor,BasisTrace.DonorIndex(:,no), ...
                'Traced shuffled donor assignment');


            CompareExact( ...
                donor,CurrentResults.DonorIndex(:,no), ...
                'Stored shuffled donor assignment');


            Historical.DonorIndex(:,no) = donor;


            DonorCounts = DonorCounts+S;

            DonorSplitCounts = DonorSplitCounts+1;
        end



        %% 5.8. Historical spectral cutoff loop

        for k = 1:NumK

            K = KValues(k);



            %% 5.8.1. Historical FC feature allocation

            FC = cell(NumSessions,NumDirections);


            for session = 1:NumSessions

                for direction = 1:NumDirections

                    FC{session,direction} = ...
                        zeros(S,NumEdges,'single');
                end
            end



            %% 5.8.2. Individual filtered FC

            for s = 1:S

                if IsPopulation

                    HistoricalU = U_Pop;

                    MigratedU = BasisTrace.U{no};

                else

                    HistoricalU = ...
                        IndividualU{donor(s)};


                    MigratedU = Trace.IndividualU{ ...
                        BasisTrace.DonorIndex(s,no)};
                end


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


                    % Recompute revised FC matrices
                    % for direct individual comparison.
                    [FL_New,FH_New] = ...
                        GSPTB_ComputeFilteredFC( ...
                        MigratedU,X,FD,K, ...
                        Cfg.Data.ScrubbingThreshold);


                    ErrorLow = CompareExact( ...
                        FL,FL_New, ...
                        'Individual low-pass FC');


                    ErrorHigh = CompareExact( ...
                        FH,FH_New, ...
                        'Individual high-pass FC');


                    IndividualFCMaxErrors(c) = max( ...
                        [IndividualFCMaxErrors(c), ...
                        ErrorLow,ErrorHigh]);


                    PairedFCCounts(c) = ...
                        PairedFCCounts(c)+1;


                    IndividualFCCounts(c) = ...
                        IndividualFCCounts(c)+2;


                    assert(all(isfinite(FL(:))));

                    assert(all(isfinite(FH(:))));


                    % Historical implicit conversion
                    % to single-precision FC features.
                    FC{session,1}(s,:) = FL(Mask);

                    FC{session,2}(s,:) = FH(Mask);


                    if K == R

                        CompareExact( ...
                            FL_New,FH_New, ...
                            'Terminal full-spectrum FC');


                        TerminalFCCounts(c) = ...
                            TerminalFCCounts(c)+1;
                    end
                end
            end



            %% 5.8.3. Cohort-level feature comparisons

            for session = 1:NumSessions

                for direction = 1:NumDirections

                    CurrentFC = ...
                        BasisTrace.Features{k,no}{ ...
                        session,direction};


                    assert(isa(CurrentFC,'single'));

                    assert(isequal( ...
                        size(CurrentFC),[S,NumEdges]));


                    Error = CompareExact( ...
                        FC{session,direction}, ...
                        CurrentFC, ...
                        'Cohort-level FC features');


                    FeatureMaxErrors(c) = max( ...
                        FeatureMaxErrors(c),Error);


                    FeatureCounts(c) = ...
                        FeatureCounts(c)+1;
                end
            end



            %% 5.8.4. Historical kernels and prediction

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
                        FC{session,direction}'));


                    assert(all(isfinite(Ker(:))));


                    CurrentKer = BasisTrace.Kernels{ ...
                        k,no,session,direction};


                    Error = CompareExact( ...
                        Ker,CurrentKer, ...
                        'Subject similarity kernel');


                    KernelMaxErrors(c) = max( ...
                        KernelMaxErrors(c),Error);


                    KernelCounts(c) = ...
                        KernelCounts(c)+1;


                    SymmetryError = max(abs( ...
                        CurrentKer-CurrentKer'),[],'all');


                    DiagonalError = max(abs( ...
                        diag(CurrentKer)-1));


                    Eigenvalues = eig( ...
                        (CurrentKer+CurrentKer')/2);


                    KernelSymmetryErrors(c) = max( ...
                        KernelSymmetryErrors(c), ...
                        SymmetryError);


                    KernelDiagonalErrors(c) = max( ...
                        KernelDiagonalErrors(c), ...
                        DiagonalError);


                    MinimumKernelEigenvalues(c) = min( ...
                        MinimumKernelEigenvalues(c), ...
                        min(Eigenvalues));


                    assert(SymmetryError <= Tolerance);

                    assert(DiagonalError <= Tolerance);

                    assert(min(Eigenvalues) >= -1e-10);


                    % Historical single-outer-split KRR.
                    Pred = ...
                        GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                        Ker,B,PredOptsSession,no);


                    for m = 1:NumPredictionFields

                        Field = PredictionFields{m};


                        Historical.(Field)( ...
                            k,no,:,session,direction) = ...
                            reshape(Pred.(Field)(no,:), ...
                            1,1,NumFactors);
                    end



                    %% 5.8.5. Single-outer-split execution

                    RevisedPredOpts = PredOptsSession;

                    RevisedPredOpts.IncludeIntercept = false;


                    RevisedPred = ...
                        GSPTB_KernelRidgeRegression_MultiTarget( ...
                        CurrentKer,double(B), ...
                        RevisedPredOpts,no);


                    OtherOuter = setdiff(1:NumOuter,no);


                    for m = 1:NumPredictionFields

                        Field = PredictionFields{m};


                        CurrentValue = ...
                            RevisedPred.(Field);


                        assert(isequal( ...
                            size(CurrentValue), ...
                            [NumOuter,NumFactors]));


                        assert(all(isnan( ...
                            CurrentValue(OtherOuter,:)), ...
                            'all'));


                        assert(all(isfinite( ...
                            CurrentValue(no,:))));


                        StoredValue = reshape( ...
                            CurrentResults.(Field)( ...
                            k,no,:,session,direction), ...
                            1,NumFactors);


                        CompareExact( ...
                            CurrentValue(no,:), ...
                            StoredValue, ...
                            'Single-outer-split prediction');
                    end


                    OuterIndexCounts(c) = ...
                        OuterIndexCounts(c)+1;
                end
            end


            clear FC CurrentFC Ker CurrentKer;
            clear FL FH FL_New FH_New Pred RevisedPred;
        end


        fprintf(['Historical outer split %d/%d: ' ...
            '%.2f seconds\n'], ...
            no,NumOuter,toc(OuterTimer));
    end



    %% 5.9. Final prediction comparisons

    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        HistoricalValue = Historical.(Field);

        MigratedValue = CurrentResults.(Field);


        assert(isequal( ...
            size(HistoricalValue), ...
            size(MigratedValue)));


        assert(strcmp( ...
            class(HistoricalValue), ...
            class(MigratedValue)));


        assert(all(isfinite(HistoricalValue(:))));

        assert(all(isfinite(MigratedValue(:))));


        Difference = abs( ...
            HistoricalValue-MigratedValue);


        PredictionCounts(c,m) = numel(Difference);

        PredictionExactCounts(c,m) = ...
            nnz(Difference == 0);

        PredictionMaxErrors(c,m) = ...
            max(Difference(:));


        if strcmp(Field,'R2_Cova')

            assert(PredictionMaxErrors(c,m) ...
                <= Tolerance);

        else

            assert(PredictionMaxErrors(c,m) == 0);
        end


        % Both filtering directions retain the
        % complete basis at the terminal cutoff.
        for no = 1:NumOuter

            for session = 1:NumSessions

                CompareExact( ...
                    MigratedValue(end,no,:,session,1), ...
                    MigratedValue(end,no,:,session,2), ...
                    'Terminal full-spectrum prediction');


                TerminalPredictionCounts(c) = ...
                    TerminalPredictionCounts(c)+1;
            end
        end


        fprintf(['%s: exact=%d/%d, ' ...
            'maximum error=%.9g\n'], ...
            Field,PredictionExactCounts(c,m), ...
            PredictionCounts(c,m), ...
            PredictionMaxErrors(c,m));
    end



    %% 5.10. Historical metadata and storage

    ExpectedMetadata = struct();


    if IsPopulation

        ExpectedMetadata.BasisType = ...
            'PopulationFromOuterTraining';

        ExpectedMetadata.PopulationMethod = c;

        ExpectedMetadata.PopulationName = ...
            ConfigurationName;

        ExpectedMetadata.PropertyIndex = ...
            PropertyIndex;

        ExpectedMetadata.NumDistanceBins = nbins;

    else

        ExpectedMetadata.BasisType = ...
            'ShuffledIndividualWithinOuterPartition';

        ExpectedMetadata.Realization = Realization;

        ExpectedMetadata.SeedBase = SeedBase;


        CompareExact( ...
            Historical.DonorIndex, ...
            CurrentResults.DonorIndex, ...
            'Complete shuffled donor matrix');
    end


    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = SubjectIndices;


    MetadataFields = fieldnames(ExpectedMetadata);


    for m = 1:numel(MetadataFields)

        Field = MetadataFields{m};


        assert(isequaln( ...
            CurrentResults.(Field), ...
            ExpectedMetadata.(Field)), ...
            'Metadata mismatch: %s.',Field);


        MetadataCounts(c) = MetadataCounts(c)+1;
    end


    for m = 1:NumPredictionFields

        assert(isequal( ...
            size(CurrentResults.(PredictionFields{m})), ...
            ExpectedDimensions));
    end


    assert(islogical(CurrentResults.Completed));

    assert(isequal( ...
        size(CurrentResults.Completed), ...
        CompletionDimensions));

    assert(all(CurrentResults.Completed(:)));


    assert(isequal( ...
        size(CurrentResults.Runtime), ...
        CompletionDimensions));

    assert(all(isfinite(CurrentResults.Runtime(:))));

    assert(all(CurrentResults.Runtime(:) >= 0));


    Variables = whos('-file',OutputFile);


    assert(isequal( ...
        sort({Variables.name}), ...
        sort({'Results','PredOpts','Cfg'})));


    TraceVariables = whos('-file',TraceFile);


    assert(isequal( ...
        {TraceVariables.name},{'ValidationTrace'}));


    StorageCounts(c) = StorageCounts(c)+1;


    HistoricalTimes(c) = toc(HistoricalTimer);



    %% 5.11. Configuration completion

    fprintf('\nConfiguration validated: %s\n', ...
        ConfigurationName);

    fprintf('Migrated execution time: %.2f seconds\n', ...
        ProductionTimes(c));

    fprintf('Historical comparison time: %.2f seconds\n', ...
        HistoricalTimes(c));


    % Release the large configuration-specific
    % trace before processing the next configuration.
    clear Trace BasisTrace Current CurrentResults;
    clear Historical HistoricalValue MigratedValue;
    clear CurrentValue Difference StoredValue;


    delete(TraceFile);
end



%% 6. Numerical comparison outcomes


%% 6.1. Test 1 - Shared initialization

assert(all(InitializationCounts == 1));


TestsPassed = TestsPassed+1;

fprintf('\nTest 1: Shared initialization -- PASS\n');



%% 6.2. Test 2 - Structural connectivity

assert(all(NativeStructuralCounts == S));

assert(all(DoubleStructuralCounts(1:4) == S));

assert(DoubleStructuralCounts(5) == 0);


TestsPassed = TestsPassed+1;

fprintf('Test 2: Structural connectivity -- PASS\n');



%% 6.3. Test 3 - Individualized harmonic bases

assert(IndividualLCounts == S);

assert(IndividualUCounts == S);

assert(IndividualLambdaCounts == S);

assert(all(IndividualMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 3: Individualized harmonics -- PASS\n');



%% 6.4. Test 4 - Population harmonic bases

assert(all(PopulationACounts == NumOuter));

assert(all(PopulationLCounts == NumOuter));

assert(all(PopulationUCounts == NumOuter));

assert(all(PopulationLambdaCounts == NumOuter));

assert(all(PopulationMaxErrors(:) == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 4: Population harmonic bases -- PASS\n');



%% 6.5. Test 5 - Population training-set isolation

assert(all(PopulationIsolationCounts == NumOuter));


TestsPassed = TestsPassed+1;

fprintf('Test 5: Population training-set isolation -- PASS\n');



%% 6.6. Test 6 - Shuffled donor assignments

assert(DonorCounts == S*NumOuter);

assert(DonorSplitCounts == NumOuter);

assert(RNGPreservationCounts == NumOuter);


TestsPassed = TestsPassed+1;

fprintf('Test 6: Shuffled donor assignments -- PASS\n');



%% 6.7. Test 7 - Individual filtered FC

ExpectedPairedFCCount = ...
    S*NumSessions*NumK*NumOuter;


assert(all(PairedFCCounts == ExpectedPairedFCCount));

assert(all(IndividualFCCounts == ...
    ExpectedPairedFCCount*NumDirections));

assert(all(IndividualFCMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 7: Individual filtered FC -- PASS\n');



%% 6.8. Test 8 - Cohort-level features and kernels

ExpectedKernelCount = ...
    NumK*NumOuter*NumSessions*NumDirections;


assert(all(FeatureCounts == ExpectedKernelCount));

assert(all(KernelCounts == ExpectedKernelCount));

assert(all(FeatureMaxErrors == 0));

assert(all(KernelMaxErrors == 0));


TestsPassed = TestsPassed+1;

fprintf('Test 8: Features and kernels -- PASS\n');



%% 6.9. Test 9 - Behavioral prediction

assert(all(PredictionCounts(:) == ...
    prod(ExpectedDimensions)));


assert(all(PredictionMaxErrors(:,1) == 0));

assert(all(PredictionMaxErrors(:,2) <= Tolerance));

assert(all(PredictionMaxErrors(:,3) == 0));


assert(all(OuterIndexCounts == ExpectedKernelCount));


TestsPassed = TestsPassed+1;

fprintf('Test 9: Behavioral prediction -- PASS\n');



%% 6.10. Test 10 - Terminal consistency and storage

assert(all(TerminalFCCounts == ...
    S*NumOuter*NumSessions));


assert(all(TerminalPredictionCounts == ...
    NumOuter*NumSessions*NumPredictionFields));


assert(all(StorageCounts == 1));


% Eight metadata fields for each population
% configuration and six for the shuffled one.
assert(isequal(MetadataCounts,[8;8;8;8;6]));


TestsPassed = TestsPassed+1;

fprintf('Test 10: Terminal consistency and storage -- PASS\n');



%% 7. Checkpoint recovery validation


%% 7.1. Test 11 - Recover incomplete executions

fprintf('\nTesting checkpoint recovery...\n');


% Test one population configuration and the
% shuffled individualized configuration.
ResumeConfigurations = [1,5];


% Simulate:
%   Outer splits 1-4: complete.
%   Outer split 5: first three cutoffs complete.
%
% This exercises partial-outer-split recovery
% while limiting redundant validation computations.
PartialOuter = NumOuter;

NumCompletedCutoffs = 3;

Remaining = NumCompletedCutoffs+1:NumK;


RecoveredScalarCount = 0;

RecoveredKernelCount = 0;

ResumeTimes = zeros(numel(ResumeConfigurations),1);


for i = 1:numel(ResumeConfigurations)

    c = ResumeConfigurations(i);


    CurrentDirectory = fullfile( ...
        ResumeDirectory,ConfigurationNames{c});


    mkdir(CurrentDirectory);


    Checkpoint = MigratedResults{c};


    Checkpoint.Results.Completed( ...
        Remaining,PartialOuter) = false;


    Checkpoint.Results.Runtime( ...
        Remaining,PartialOuter) = NaN;


    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        Checkpoint.Results.(Field)( ...
            Remaining,PartialOuter,:,:,:) = NaN;
    end


    OutputFile = fullfile( ...
        CurrentDirectory,OutputFilenames{c});


    save(OutputFile,'-struct','Checkpoint','-v7.3');


    ResumeOpts = ConfigurationOptions{c};

    ResumeOpts.DataDirSave = CurrentDirectory;

    ResumeOpts.Resume = true;


    ResumeTimer = tic;


    RunProductionScript(ScriptFile,ResumeOpts);


    ResumeTimes(i) = toc(ResumeTimer);


    Recovered = load(OutputFile);

    Original = MigratedResults{c};



    %% 7.1.1. Recovered scientific outputs

    for m = 1:NumPredictionFields

        Field = PredictionFields{m};


        CompareExact( ...
            Original.Results.(Field), ...
            Recovered.Results.(Field), ...
            'Recovered prediction results');


        RecoveredScalarCount = ...
            RecoveredScalarCount+ ...
            numel(Recovered.Results.(Field));
    end


    assert(isequaln(Recovered.Cfg,Original.Cfg));

    assert(isequaln( ...
        Recovered.PredOpts,Original.PredOpts));


    assert(all(Recovered.Results.Completed(:)));

    assert(all(isfinite(Recovered.Results.Runtime(:))));

    assert(all(Recovered.Results.Runtime(:) >= 0));


    PreviouslyCompleted = ...
        Checkpoint.Results.Completed;


    CompareExact( ...
        Original.Results.Runtime(PreviouslyCompleted), ...
        Recovered.Results.Runtime(PreviouslyCompleted), ...
        'Preserved checkpoint runtimes');


    % Compare every scientific field and metadata
    % entry, excluding the newly measured runtimes.
    CompareRecovered = rmfield( ...
        Recovered.Results,'Runtime');

    CompareOriginal = rmfield( ...
        Original.Results,'Runtime');


    assert(isequaln(CompareRecovered,CompareOriginal));



    %% 7.1.2. Recovered validation intermediates

    TraceFile = fullfile( ...
        CurrentDirectory,TraceFilename);


    TraceData = load(TraceFile,'ValidationTrace');

    ResumeTrace = TraceData.ValidationTrace;


    BasisTrace = ResumeTrace.Bases.( ...
        ConfigurationNames{c});


    clear TraceData;


    assert(all(cellfun(@isempty, ...
        BasisTrace.Features(PreviouslyCompleted))));


    for no = 1:NumOuter

        for k = 1:NumK

            for session = 1:NumSessions

                for direction = 1:NumDirections

                    CurrentKer = BasisTrace.Kernels{ ...
                        k,no,session,direction};


                    if PreviouslyCompleted(k,no)

                        assert(isempty(CurrentKer));

                    else

                        assert(isequal( ...
                            size(CurrentKer),[S,S]));


                        assert(all(isfinite( ...
                            CurrentKer(:))));


                        % Independently reconstruct
                        % the resumed kernel from its
                        % traced feature matrix.
                        CurrentFC = ...
                            BasisTrace.Features{k,no}{ ...
                            session,direction};


                        ReferenceKer = corr( ...
                            double(CurrentFC'));


                        CompareExact( ...
                            ReferenceKer,CurrentKer, ...
                            'Recovered subject kernel');


                        RecoveredKernelCount = ...
                            RecoveredKernelCount+1;
                    end
                end
            end
        end
    end


    if c == 5

        CompareExact( ...
            Original.Results.DonorIndex, ...
            Recovered.Results.DonorIndex, ...
            'Recovered shuffled donor assignments');


        CompareExact( ...
            Original.Results.DonorIndex, ...
            BasisTrace.DonorIndex, ...
            'Regenerated shuffled donor assignments');
    end


    clear ResumeTrace BasisTrace CurrentFC CurrentKer;

    delete(TraceFile);



    %% 7.1.3. Resumption of completed checkpoints

    RunProductionScript(ScriptFile,ResumeOpts);


    assert(isequaln(load(OutputFile),Recovered));


    if isfile(TraceFile)

        delete(TraceFile);
    end


    fprintf('Checkpoint recovery validated: %s\n', ...
        ConfigurationNames{c});
end


ExpectedRecoveredKernels = ...
    numel(ResumeConfigurations)* ...
    numel(Remaining)*NumSessions*NumDirections;


assert(RecoveredKernelCount == ...
    ExpectedRecoveredKernels);


assert(RecoveredScalarCount == ...
    numel(ResumeConfigurations)* ...
    prod(ExpectedDimensions)*NumPredictionFields);


TestsPassed = TestsPassed+1;

fprintf('Test 11: Checkpoint recovery -- PASS\n');



%% 7.2. Test 12 - Reject incompatible checkpoints

fprintf('\nTesting incompatible checkpoints...\n');


InvalidOpts = ConfigurationOptions{1};

InvalidOpts.DataDirSave = InvalidDirectory;

InvalidOpts.Resume = true;


InvalidFile = fullfile( ...
    InvalidDirectory,OutputFilenames{1});


BaseCheckpoint = MigratedResults{1};


NumRejected = 0;



% Case 1: Incompatible analysis configuration.
Invalid = BaseCheckpoint;

Invalid.Cfg.Data.ScrubbingThreshold = ...
    Invalid.Cfg.Data.ScrubbingThreshold/2;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint configuration differs.');


NumRejected = NumRejected+1;



% Case 2: Incompatible prediction settings.
Invalid = BaseCheckpoint;

Invalid.PredOpts.Lambda = ...
    Invalid.PredOpts.Lambda*2;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint prediction settings differ.');


NumRejected = NumRejected+1;



% Case 3: Incompatible population method.
Invalid = BaseCheckpoint;

Invalid.Results.PopulationMethod = 2;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: PopulationMethod.');


NumRejected = NumRejected+1;



% Case 4: Incompatible distance-bin count.
Invalid = BaseCheckpoint;

Invalid.Results.NumDistanceBins = nbins+1;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: NumDistanceBins.');


NumRejected = NumRejected+1;



% Case 5: Incompatible result dimensions.
Invalid = BaseCheckpoint;

Invalid.Results.R2 = ...
    Invalid.Results.R2(1:end-1,:,:,:,:);


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Unexpected checkpoint dimensions: R2.');


NumRejected = NumRejected+1;



% Case 6: Noncontiguous completion sequence.
Invalid = BaseCheckpoint;

Invalid.Results.Completed(2,1) = false;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint completion sequence is inconsistent.');


NumRejected = NumRejected+1;



% Case 7: Existing output with resumption disabled.
Invalid = BaseCheckpoint;


NoResumeOpts = InvalidOpts;

NoResumeOpts.Resume = false;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,NoResumeOpts, ...
    'Output file already exists.');


NumRejected = NumRejected+1;



% Case 8: Incompatible shuffled realization.
InvalidOpts = ConfigurationOptions{5};

InvalidOpts.DataDirSave = InvalidDirectory;

InvalidOpts.Resume = true;


InvalidFile = fullfile( ...
    InvalidDirectory,OutputFilenames{5});


BaseCheckpoint = MigratedResults{5};


Invalid = BaseCheckpoint;

Invalid.Results.Realization = Realization+1;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: Realization.');


NumRejected = NumRejected+1;



% Case 9: Incompatible shuffled random seed.
Invalid = BaseCheckpoint;

Invalid.Results.SeedBase = SeedBase+1;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Checkpoint metadata differs: SeedBase.');


NumRejected = NumRejected+1;



% Case 10: Incompatible saved donor assignment.
Invalid = BaseCheckpoint;


TrainSubjects = Splits.tt{1}(:);


% Swap two saved donors within the training
% partition. This preserves donor membership
% but changes the historical assignment.
SubjectsToModify = TrainSubjects(1:2);


Invalid.Results.DonorIndex(SubjectsToModify,1) = ...
    flipud(Invalid.Results.DonorIndex( ...
    SubjectsToModify,1));


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Saved donor assignment differs');


NumRejected = NumRejected+1;



% Case 11: Missing donor assignment for a
% previously completed outer split.
Invalid = BaseCheckpoint;

Invalid.Results.DonorIndex(:,1) = NaN;


CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,InvalidOpts, ...
    'Missing donor assignment for completed split.');


NumRejected = NumRejected+1;


assert(NumRejected == 11);


TestsPassed = TestsPassed+1;

fprintf('Test 12: Incompatible checkpoints -- PASS\n');



%% 8. Validation summary


%% 8.1. Structural and harmonic comparisons

fprintf('\nStructural input comparisons:\n');

fprintf('Native structural matrices: %d\n', ...
    sum(NativeStructuralCounts));

fprintf('Double-precision structural matrices: %d\n', ...
    sum(DoubleStructuralCounts));


fprintf('\nIndividualized harmonic comparisons:\n');

fprintf('Laplacians: %d\n',IndividualLCounts);

fprintf('Harmonic bases: %d\n',IndividualUCounts);

fprintf('Eigenvalue vectors: %d\n', ...
    IndividualLambdaCounts);

fprintf('Maximum error: %.9g\n', ...
    max(IndividualMaxErrors));


fprintf('\nPopulation harmonic comparisons:\n');

fprintf('Connectomes: %d\n',sum(PopulationACounts));

fprintf('Laplacians: %d\n',sum(PopulationLCounts));

fprintf('Harmonic bases: %d\n',sum(PopulationUCounts));

fprintf('Eigenvalue vectors: %d\n', ...
    sum(PopulationLambdaCounts));

fprintf('Maximum error: %.9g\n', ...
    max(PopulationMaxErrors(:)));

fprintf('Training-set isolation checks: %d\n', ...
    sum(PopulationIsolationCounts));



%% 8.2. Shuffled donor comparisons

fprintf('\nShuffled donor validation:\n');

fprintf('Exact donor assignments: %d\n',DonorCounts);

fprintf('Validated outer partitions: %d\n', ...
    DonorSplitCounts);

fprintf('Historical RNG preservation checks: %d\n', ...
    RNGPreservationCounts);

fprintf('Self-assignments: 0\n');

fprintf('Cross-partition assignments: 0\n');



%% 8.3. Filtered FC and kernel comparisons

fprintf('\nFiltered FC and kernel comparisons:\n');


fprintf('%-32s %10s %10s %10s\n', ...
    'Configuration','FC','Features','Kernels');


for c = 1:NumConfigurations

    fprintf('%-32s %10d %10d %10d\n', ...
        ConfigurationNames{c}, ...
        IndividualFCCounts(c), ...
        FeatureCounts(c), ...
        KernelCounts(c));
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

fprintf('Exact kernel matches: %d\n', ...
    sum(KernelCounts));

fprintf('Kernel maximum error: %.9g\n', ...
    max(KernelMaxErrors));

fprintf('Maximum kernel symmetry error: %.9g\n', ...
    max(KernelSymmetryErrors));

fprintf('Maximum kernel diagonal error: %.9g\n', ...
    max(KernelDiagonalErrors));

fprintf('Minimum kernel eigenvalue: %.9g\n', ...
    min(MinimumKernelEigenvalues));



%% 8.4. Behavioral prediction comparisons

fprintf('\nBehavioral prediction comparisons:\n');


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

fprintf('Single-outer-split prediction checks: %d\n', ...
    sum(OuterIndexCounts));



%% 8.5. Terminal consistency and storage

fprintf('\nTerminal consistency and storage:\n');

fprintf('Exact terminal FC comparisons: %d\n', ...
    sum(TerminalFCCounts));

fprintf('Exact terminal prediction checks: %d\n', ...
    sum(TerminalPredictionCounts));

fprintf('Metadata fields compared: %d\n', ...
    sum(MetadataCounts));

fprintf('Scientific result archives: %d\n', ...
    sum(StorageCounts));



%% 8.6. Checkpoint recovery

fprintf('\nCheckpoint recovery summary:\n');

fprintf('Recovered harmonic configurations: %d\n', ...
    numel(ResumeConfigurations));

fprintf('Exact recovered scalar outputs: %d\n', ...
    RecoveredScalarCount);

fprintf('Recomputed kernels: %d\n', ...
    RecoveredKernelCount);

fprintf('Incompatible checkpoints rejected: %d/11\n', ...
    NumRejected);

fprintf('Completed checkpoints unchanged: yes\n');

fprintf('Checkpoint recovery time: %.2f seconds\n', ...
    sum(ResumeTimes));



%% 8.7. Execution times

fprintf('\nConfiguration execution times:\n');


fprintf('%-32s %12s %12s\n', ...
    'Configuration','Migrated','Historical');


for c = 1:NumConfigurations

    fprintf('%-32s %12.2f %12.2f\n', ...
        ConfigurationNames{c}, ...
        ProductionTimes(c), ...
        HistoricalTimes(c));
end



%% 8.8. Global validation outcome

assert(TestsPassed == NumTests);


clear Cleanup;


assert(~isfolder(TemporaryDirectory), ...
    'Temporary validation directory was not removed.');


fprintf('\nGlobal integration validation summary:\n');

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Migrated execution time: %.2f seconds\n', ...
    sum(ProductionTimes));

fprintf('Historical comparison time: %.2f seconds\n', ...
    sum(HistoricalTimes));

fprintf('Total validation time: %.2f seconds\n', ...
    toc(ValidationTimer));

fprintf('Temporary validation files removed: yes\n');


fprintf('\nLayer 3 integration validation completed.\n');



%% Local function - Historical population connectome

function A_Pop = HistoricalPopulationConnectome( ...
    A,idx,PopulationMethod,dist,hemiid,nbins)

    % Historical population construction dispatcher,
    % using archived numerical implementations.

    switch PopulationMethod

        case 1

            A_Pop = ...
                GSPTB_ComputePopulationAverage_Original( ...
                A,idx);


        case 2

            A_Pop = ...
                GSPTB_ComputePopulationAverageNonZero_Original( ...
                A,idx);


        case 3

            A_Pop = ...
                GSPTB_ComputePopulationAverage_Original( ...
                A,idx);


            G = ...
                GSPTB_ComputePopulationConsensusMask_Original( ...
                A,idx,dist,hemiid,nbins);


            A_Pop = A_Pop.*G;


        case 4

            A_Pop = ...
                GSPTB_ComputePopulationAverageNonZero_Original( ...
                A,idx);


            G = ...
                GSPTB_ComputePopulationConsensusMask_Original( ...
                A,idx,dist,hemiid,nbins);


            A_Pop = A_Pop.*G;


        otherwise

            error(['PopulationMethod must be ' ...
                'an integer from 1 to 4.']);
    end
end



%% Local function - Historical shuffled assignment

function donor = HistoricalDerangeGroup(group,stream)

    % Historical derangeGroup implementation.

    group = group(:);

    n = numel(group);


    assert(n > 1, ...
        'Cannot derange a group of fewer than two subjects.');


    order = randperm(stream,n);

    shift = randi(stream,n-1);


    donor = zeros(n,1);


    donor(order) = group( ...
        order([shift+1:n,1:shift]));


    assert(all(donor ~= group));
end



%% Local function - Eigendecomposition diagnostics

function ValidateEigendecomposition(L,U,Lambda)

    R = size(U,1);


    assert(isequal(size(L),[R,R]));

    assert(isequal(size(U),[R,R]));

    assert(numel(Lambda) == R);


    assert(isreal(L));

    assert(isreal(U));

    assert(isreal(Lambda));


    assert(all(isfinite(L(:))));

    assert(all(isfinite(U(:))));

    assert(all(isfinite(Lambda(:))));


    if isa(U,'single')

        Tolerance = 1e-5;

    else

        Tolerance = 1e-10;
    end


    L = double(L);

    U = double(U);

    Lambda = double(Lambda(:));


    % The historical harmonic computation
    % diagonalizes the symmetrized Laplacian.
    L = (L+L')/2;


    OrthogonalityError = norm( ...
        U'*U-eye(R),'fro')/sqrt(R);


    EigenResidual = norm( ...
        L*U-U.*Lambda','fro') / ...
        max(1,norm(L,'fro'));


    assert(OrthogonalityError <= Tolerance);

    assert(EigenResidual <= Tolerance);


    assert(all(diff(Lambda) >= -Tolerance));

    assert(min(Lambda) >= -Tolerance);

    assert(max(Lambda) <= 2+Tolerance);
end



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



%% Local function - Invalid checkpoint validation

function CheckInvalidCheckpoint( ...
    Invalid,InvalidFile,ScriptFile,ExecutionOpts,Message)

    save(InvalidFile,'-struct','Invalid','-v7.3');


    Rejected = false;


    try

        RunProductionScript(ScriptFile,ExecutionOpts);

    catch ME

        % Require the intended rejection rather
        % than accepting an unrelated runtime error.
        assert(contains(ME.message,Message), ...
            'Unexpected error: %s',ME.message);


        Rejected = true;
    end


    assert(Rejected, ...
        'An incompatible checkpoint was accepted.');


    % Rejected checkpoints must remain unchanged.
    assert(isequaln(load(InvalidFile),Invalid));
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