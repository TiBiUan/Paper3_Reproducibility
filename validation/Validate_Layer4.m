% Validate_Layer4
%
% Description:
%   Integration validation of Paper 3 - Layer 4:
%   Affinity graph construction.
%
%   Compares the migrated production pipeline against
%   the historical numerical implementation using
%   empirical HCP data and reduced prediction settings.
%
%   All 24 historical affinity configurations are
%   examined:
%
%       - Gaussian, cosine and Spearman kernels
%       - kNN and MST sparsification
%       - Target densities of 0.1, 0.2, 0.3 and 0.4
%
% Notes:
%   - Consolidated input loaders are shared between
%     the migrated and historical pathways.
%   - Historical numerical functions are used for
%     affinity construction, sparsification, harmonic
%     extraction, filtered FC and behavioral prediction.
%   - Historical Pearson kernels are computed inline.
%   - Configurations are validated sequentially to
%     limit memory consumption.
%   - Temporary output files are removed after
%     validation.
%   - Full-cohort production results are not modified.
%
% Dependencies:
%   Script_Layer4
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeAffinityMatrix_Original
%   GSPTB_SparsifyAffinityMatrix_Original
%   GSPTB_ComputeNormalizedLaplacian_Original
%   GSPTB_ComputeSortedHarmonics_Original
%   GSPTB_ComputeFilteredFC_Original
%   GSPTB_KernelRidgeRegression_MultiTarget_Original



%% 1. Initialization

clear;
clc;

ValidationTimer = tic;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

ValidationDir = fileparts(mfilename('fullpath'));

RepositoryRoot = fileparts(ValidationDir);

ScriptFile = fullfile( ...
    RepositoryRoot,'scripts','Script_Layer4.m');

assert(isfile(ScriptFile));

TemporaryDir = tempname;

mkdir(TemporaryDir);

CleanupObject = onCleanup( ...
    @() RemoveTemporaryDirectory(TemporaryDir));

ProductionDir = fullfile(TemporaryDir,'Production');

ResumeDir = fullfile(TemporaryDir,'Resume');

InvalidDir = fullfile(TemporaryDir,'Invalid');

mkdir(ProductionDir);

mkdir(ResumeDir);

mkdir(InvalidDir);



%% 2. Reduced empirical configuration


%% 2.1. Analysis settings

ToLoad = round(linspace(1,875,60));

KValues = [5,54,108,162,216];

NumOuterSplits = 5;

NumInnerFolds = 3;

LambdaGrid = logspace(-4,4,25);


Tolerance = 1e-10;

PredictionTolerance = 1e-12;


Cfg = GSPTB_Paper3Config();

Cfg.Data.ToLoad = ToLoad;

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];


Cfg.Prediction.NumOuterSplits = NumOuterSplits;

Cfg.Prediction.NumInnerFolds = NumInnerFolds;

Cfg.Prediction.Lambda = LambdaGrid;


[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);


Cfg.Filtering.KValues = KValues;



%% 2.2. Empirical data loading

Data = GSPTB_LoadPaper3Data(Cfg,Root);


S = Data.NumSubjects;

R = Data.NumRegions;


assert(S == 60);

assert(R == 216);


assert(isequal(Data.RegionIndices(:), ...
    [1:108,136:243]'));


PropertyIndex = 3;


Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,PropertyIndex);


FDAll = Data.FramewiseDisplacement;


FactorNames = Cfg.Behavior.Names;

NumFactors = numel(FactorNames);


B = [Data.FactorScores.MentalHealth, ...
     Data.FactorScores.Cognition, ...
     Data.FactorScores.ProcessingSpeed, ...
     Data.FactorScores.SubstanceUse];


Mask = triu(true(R),1);

NumEdges = nnz(Mask);


NumK = numel(KValues);

NumSessions = 2;

NumDirections = 2;



%% 2.3. Shared family-aware prediction partitions

PreviousRNG = rng;

rng(42,'twister');


Splits = CreateReducedSplits( ...
    Data.FamilyKernel, ...
    NumOuterSplits,NumInnerFolds);


rng(PreviousRNG);


PredOpts = struct();

PredOpts.NumOuterSplits = NumOuterSplits;

PredOpts.NumInnerFolds = NumInnerFolds;

PredOpts.LeftOutFraction = ...
    Cfg.Prediction.LeftOutFraction;

PredOpts.Lambda = LambdaGrid;

PredOpts.FamilyKernel = Data.FamilyKernel;

PredOpts.IncludeIntercept = false;


PredOpts.Covariate_REST1 = reshape( ...
    mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

PredOpts.Covariate_REST2 = reshape( ...
    mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);


PredOpts.Splits = Splits;



%% 2.4. Production execution options

ExecutionOpts = struct();

ExecutionOpts.Root = Root;

ExecutionOpts.DataDirSave = ProductionDir;

ExecutionOpts.ValidationMode = true;

ExecutionOpts.Resume = false;


ExecutionOpts.ToLoad = ToLoad;

ExecutionOpts.NumOuterSplits = NumOuterSplits;

ExecutionOpts.NumInnerFolds = NumInnerFolds;

ExecutionOpts.Lambda = LambdaGrid;

ExecutionOpts.KValues = KValues;

ExecutionOpts.Splits = Splits;



%% 3. Historical configuration enumeration

KerNames = {'gaussian','cosine','spearman'};

SparsityLevels = [0.1,0.2,0.3,0.4];

SparsType = {'knn','mst'};


Configurations = struct( ...
    'Kernel',{}, ...
    'Sparsification',{}, ...
    'TargetDensity',{}, ...
    'Parameter',{}, ...
    'Label',{}, ...
    'OutputFilename',{});


c = 0;


for ker = 1:numel(KerNames)

    for sl = 1:numel(SparsityLevels)

        for st = 1:numel(SparsType)

            c = c+1;


            Configurations(c).Kernel = KerNames{ker};

            Configurations(c).Sparsification = ...
                SparsType{st};

            Configurations(c).TargetDensity = ...
                SparsityLevels(sl);


            if strcmp(KerNames{ker},'gaussian')

                Configurations(c).Parameter = 1;

            else

                Configurations(c).Parameter = [];
            end


            Configurations(c).Label = sprintf( ...
                '%s_%s_%02d', ...
                KerNames{ker},SparsType{st}, ...
                round(100*SparsityLevels(sl)));


            Configurations(c).OutputFilename = ...
                sprintf('Paper3_Aff_%s.mat', ...
                Configurations(c).Label);
        end
    end
end


NumConfigurations = numel(Configurations);


assert(NumConfigurations == 24);


ResultDimensions = [ ...
    NumK,NumOuterSplits,NumFactors, ...
    NumSessions,NumDirections];



%% 4. Validation summary and counters

fprintf('\nPaper 3 - Layer 4 integration validation\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Configurations: %d\n',NumConfigurations);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Outer splits: %d\n',NumOuterSplits);

fprintf('Inner folds: %d\n',NumInnerFolds);

fprintf('Regularization values: %d\n',numel(LambdaGrid));


Counts = struct();

Counts.Initialization = 0;

Counts.Structural = 0;

Counts.Affinity = 0;

Counts.AffinityInfo = 0;

Counts.Sparsification = 0;

Counts.SparsificationInfo = 0;

Counts.GraphDiagnostics = 0;

Counts.Laplacian = 0;

Counts.Harmonics = 0;

Counts.Eigenvalues = 0;

Counts.SpectralDiagnostics = 0;

Counts.PairedFC = 0;

Counts.FC = 0;

Counts.Features = 0;

Counts.Kernels = 0;

Counts.R2 = 0;

Counts.R2_Cova = 0;

Counts.LambdaOpt = 0;

Counts.TerminalFC = 0;

Counts.TerminalPrediction = 0;

Counts.Metadata = 0;

Counts.Archives = 0;


MaxErrors = struct();

MaxErrors.Affinity = 0;

MaxErrors.Sparsification = 0;

MaxErrors.Laplacian = 0;

MaxErrors.Harmonics = 0;

MaxErrors.Eigenvalues = 0;

MaxErrors.FC = 0;

MaxErrors.Features = 0;

MaxErrors.Kernels = 0;

MaxErrors.R2 = 0;

MaxErrors.R2_Cova = 0;

MaxErrors.LambdaOpt = 0;

MaxErrors.Orthogonality = 0;

MaxErrors.Reconstruction = 0;

MaxErrors.EigenResidual = 0;

MaxErrors.TerminalFC = 0;

MaxErrors.TerminalPrediction = 0;


GraphSummary = struct([]);

ProductionRuntime = zeros(NumConfigurations,1);


TerminalReference = [];



%% 5. Configuration-wise integration validation

for c = 1:NumConfigurations

    ConfigurationTimer = tic;


    Current = Configurations(c);


    fprintf('\n========================================\n');

    fprintf('Configuration %d/%d: %s\n', ...
        c,NumConfigurations,Current.Label);

    fprintf('========================================\n');



    %% 5.1. Execute migrated production script

    CurrentOpts = ExecutionOpts;

    CurrentOpts.AffinityIndices = c;


    ProductionTimer = tic;


    RunProductionScript(ScriptFile,CurrentOpts);


    ProductionRuntime(c) = toc(ProductionTimer);


    OutputFile = fullfile( ...
        ProductionDir,Current.OutputFilename);


    TraceFile = fullfile( ...
        ProductionDir,'Layer4_ValidationTrace.mat');


    assert(isfile(OutputFile));

    assert(isfile(TraceFile));


    Saved = load(OutputFile, ...
        'Results','PredOpts','Cfg');


    LoadedTrace = load(TraceFile,'ValidationTrace');


    Trace = LoadedTrace.ValidationTrace;


    CurrentTrace = ...
        Trace.AffinityGraphs.(Current.Label);


    Results = Saved.Results;


    clear LoadedTrace;



    %% 5.2. Test 1 - Shared initialization

    assert(isequaln(Saved.Cfg,Cfg));

    assert(isequaln(Saved.PredOpts,PredOpts));


    CompareExact(Trace.SubjectIndices, ...
        Data.SubjectIndices,'Subject indices');

    CompareExact(Trace.RegionIndices, ...
        Data.RegionIndices,'Region indices');

    CompareExact(Trace.B,double(B), ...
        'Behavioral scores');

    CompareExact(Trace.FamilyKernel, ...
        Data.FamilyKernel,'Family kernel');

    CompareExact(Trace.Covariate_REST1, ...
        PredOpts.Covariate_REST1,'REST1 FD');

    CompareExact(Trace.Covariate_REST2, ...
        PredOpts.Covariate_REST2,'REST2 FD');


    assert(isequaln(Trace.Splits,Splits));

    assert(isequal(Trace.KValues,KValues));

    assert(Trace.PropertyIndex == PropertyIndex);

    assert(isequaln( ...
        Trace.Configurations,Configurations));

    assert(isequal(Trace.AffinityIndices,c));

    assert(isequaln( ...
        CurrentTrace.Configuration,Current));


    Counts.Initialization = ...
        Counts.Initialization+1;



    %% 5.3. Test 2 - Native structural matrices

    for s = 1:S

        CompareExact(Trace.Adj{s},Adj{s}, ...
            'Native structural matrix');


        Counts.Structural = Counts.Structural+1;
    end



    %% 5.4. Historical graph and harmonic construction

    HistoricalU = cell(S,1);


    AchievedDensity = nan(S,1);

    NumComponents = nan(S,1);

    NumIsolated = nan(S,1);

    MinDegree = nan(S,1);

    MaxDegree = nan(S,1);


    for s = 1:S

        A = Adj{s};



        %% 5.4.1. Test 3 - Affinity computation

        % The historical script relied on the default
        % Gaussian bandwidth multiplier.
        [Aff,AffinityInfo] = ...
            GSPTB_ComputeAffinityMatrix_Original( ...
            A,Current.Kernel);


        Error = CompareExact( ...
            CurrentTrace.Aff{s},Aff, ...
            'Affinity matrix');


        MaxErrors.Affinity = max( ...
            MaxErrors.Affinity,Error);


        assert(isequaln( ...
            CurrentTrace.AffinityInfo{s},AffinityInfo));


        assert(isa(Aff,'double'));

        assert(isreal(Aff));

        assert(all(isfinite(Aff(:))));

        assert(all(Aff(:) >= 0));

        assert(isequal(Aff,Aff.'));

        assert(all(diag(Aff) == 0));


        Counts.Affinity = Counts.Affinity+1;

        Counts.AffinityInfo = Counts.AffinityInfo+1;



        %% 5.4.2. Test 4 - Sparsification

        [AdjAff,SparsificationInfo] = ...
            GSPTB_SparsifyAffinityMatrix_Original( ...
            Aff,Current.TargetDensity, ...
            Current.Sparsification);


        Error = CompareExact( ...
            CurrentTrace.Adj{s},AdjAff, ...
            'Sparsified affinity matrix');


        MaxErrors.Sparsification = max( ...
            MaxErrors.Sparsification,Error);


        assert(isequaln( ...
            CurrentTrace.SparsificationInfo{s}, ...
            SparsificationInfo));


        assert(isa(AdjAff,'double'));

        assert(isreal(AdjAff));

        assert(all(isfinite(AdjAff(:))));

        assert(all(AdjAff(:) >= 0));

        assert(isequal(AdjAff,AdjAff.'));

        assert(all(diag(AdjAff) == 0));


        Retained = AdjAff > 0;


        assert(all(Aff(Retained) > 0));

        assert(isequal( ...
            AdjAff(Retained),Aff(Retained)));


        Counts.Sparsification = ...
            Counts.Sparsification+1;

        Counts.SparsificationInfo = ...
            Counts.SparsificationInfo+1;



        %% 5.4.3. Test 5 - Independent graph diagnostics

        G = graph(AdjAff);


        Degrees = degree(G);

        Components = conncomp(G);


        NumPossible = R*(R-1)/2;

        NumRetained = nnz(triu(AdjAff,1));


        AchievedDensity(s) = ...
            NumRetained/NumPossible;

        NumComponents(s) = max(Components);

        NumIsolated(s) = nnz(Degrees == 0);

        MinDegree(s) = min(Degrees);

        MaxDegree(s) = max(Degrees);


        Info = CurrentTrace.SparsificationInfo{s};


        assert(strcmp(Info.Method, ...
            Current.Sparsification));

        assert(Info.RequestedDensity == ...
            Current.TargetDensity);

        assert(Info.NumPossible == NumPossible);

        assert(Info.NumRetained == NumRetained);

        assert(Info.AchievedDensity == ...
            AchievedDensity(s));

        assert(Info.NumComponents == ...
            NumComponents(s));

        assert(Info.NumIsolated == ...
            NumIsolated(s));

        assert(Info.MinDegree == MinDegree(s));

        assert(Info.MaxDegree == MaxDegree(s));

        assert(abs(Info.MeanDegree-mean(Degrees)) ...
            <= Tolerance);


        if strcmp(Current.Sparsification,'mst')

            assert(NumComponents(s) == 1);

            assert(NumIsolated(s) == 0);


            ExpectedEdges = min( ...
                round(Current.TargetDensity*NumPossible), ...
                nnz(triu(Aff,1)));


            assert(NumRetained == ExpectedEdges);

            assert(isnan(Info.K));

        else

            assert(Info.K >= 0 && Info.K <= R-1);

            assert(Info.K == round(Info.K));
        end


        Counts.GraphDiagnostics = ...
            Counts.GraphDiagnostics+1;



        %% 5.4.4. Test 6 - Normalized Laplacian

        L = ...
            GSPTB_ComputeNormalizedLaplacian_Original( ...
            AdjAff);


        Error = CompareExact( ...
            CurrentTrace.L{s},L, ...
            'Normalized Laplacian');


        MaxErrors.Laplacian = max( ...
            MaxErrors.Laplacian,Error);


        assert(isreal(L));

        assert(all(isfinite(L(:))));


        SymmetryError = norm(L-L.','fro')/ ...
            max(1,norm(L,'fro'));


        assert(SymmetryError <= Tolerance);


        % Independent normalized Laplacian definition.
        Strength = sum(AdjAff,2);

        InvSqrt = zeros(R,1);


        Positive = Strength > 0;


        InvSqrt(Positive) = ...
            1./sqrt(Strength(Positive));


        ExpectedL = diag(double(Positive))- ...
            (InvSqrt*InvSqrt.').*AdjAff;


        DefinitionError = norm( ...
            L-ExpectedL,'fro')/ ...
            max(1,norm(ExpectedL,'fro'));


        assert(DefinitionError <= Tolerance);


        Counts.Laplacian = Counts.Laplacian+1;



        %% 5.4.5. Test 7 - Harmonics and eigenvalues

        [U,Eigenvalues] = ...
            GSPTB_ComputeSortedHarmonics_Original(L);


        HistoricalU{s} = U;


        Error = CompareExact( ...
            CurrentTrace.U{s},U, ...
            'Harmonic basis');


        MaxErrors.Harmonics = max( ...
            MaxErrors.Harmonics,Error);


        Error = CompareExact( ...
            CurrentTrace.Lambda{s},Eigenvalues, ...
            'Ordered eigenvalues');


        MaxErrors.Eigenvalues = max( ...
            MaxErrors.Eigenvalues,Error);


        Counts.Harmonics = Counts.Harmonics+1;

        Counts.Eigenvalues = Counts.Eigenvalues+1;


        assert(isreal(U));

        assert(isreal(Eigenvalues));

        assert(all(isfinite(U(:))));

        assert(all(isfinite(Eigenvalues(:))));

        assert(all(diff(Eigenvalues) >= -Tolerance));


        assert(min(Eigenvalues) >= -Tolerance);

        assert(max(Eigenvalues) <= 2+Tolerance);


        OrthogonalityError = ...
            norm(U.'*U-eye(R),'fro')/sqrt(R);


        ReconstructionError = norm( ...
            L-U*diag(Eigenvalues)*U.','fro')/ ...
            max(1,norm(L,'fro'));


        EigenResidual = norm( ...
            L*U-U.*Eigenvalues.','fro')/ ...
            max(1,norm(L,'fro'));


        assert(OrthogonalityError <= Tolerance);

        assert(ReconstructionError <= Tolerance);

        assert(EigenResidual <= Tolerance);


        MaxErrors.Orthogonality = max( ...
            MaxErrors.Orthogonality, ...
            OrthogonalityError);

        MaxErrors.Reconstruction = max( ...
            MaxErrors.Reconstruction, ...
            ReconstructionError);

        MaxErrors.EigenResidual = max( ...
            MaxErrors.EigenResidual,EigenResidual);


        % Each connected component, including an
        % isolated node, contributes a null mode under
        % the implemented Laplacian convention.
        NumNumericalZero = nnz( ...
            abs(Eigenvalues) <= Tolerance);


        assert(NumNumericalZero >= NumComponents(s));


        Counts.SpectralDiagnostics = ...
            Counts.SpectralDiagnostics+1;
    end


    CompareExact(CurrentTrace.AchievedDensity, ...
        AchievedDensity,'Achieved densities');

    CompareExact(CurrentTrace.NumComponents, ...
        NumComponents,'Connected components');

    CompareExact(CurrentTrace.NumIsolated, ...
        NumIsolated,'Isolated nodes');

    CompareExact(CurrentTrace.MinDegree, ...
        MinDegree,'Minimum degrees');

    CompareExact(CurrentTrace.MaxDegree, ...
        MaxDegree,'Maximum degrees');



    %% 5.5. Configuration-level graph summary

    GraphSummary(c).Label = Current.Label;

    GraphSummary(c).MeanDensity = mean(AchievedDensity);

    GraphSummary(c).MinDensity = min(AchievedDensity);

    GraphSummary(c).MaxDensity = max(AchievedDensity);

    GraphSummary(c).Disconnected = ...
        nnz(NumComponents > 1);

    GraphSummary(c).WithIsolatedNodes = ...
        nnz(NumIsolated > 0);

    GraphSummary(c).MinDegree = min(MinDegree);

    GraphSummary(c).MaxDegree = max(MaxDegree);



    %% 5.6. Historical filtering and prediction

    HistoricalResults = struct();

    HistoricalResults.R2 = nan(ResultDimensions);

    HistoricalResults.R2_Cova = nan(ResultDimensions);

    HistoricalResults.LambdaOpt = nan(ResultDimensions);


    for k = 1:NumK

        K = KValues(k);


        HistoricalFC = cell( ...
            NumSessions,NumDirections);


        for session = 1:NumSessions

            for direction = 1:NumDirections

                HistoricalFC{session,direction} = ...
                    zeros(S,NumEdges,'single');
            end
        end



        %% 5.6.1. Test 8 - Individual filtered FC

        for s = 1:S

            U = HistoricalU{s};


            MigratedU = CurrentTrace.U{s};


            for session = 1:NumSessions

                VariableName = ...
                    ['X_',Cfg.Tasks.Names{session}];


                X = Data.(VariableName){s};


                FD = FDAll(:,s, ...
                    (session-1)*2+(1:2));


                [FL,FH] = ...
                    GSPTB_ComputeFilteredFC_Original( ...
                    U,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);


                [MigratedFL,MigratedFH] = ...
                    GSPTB_ComputeFilteredFC( ...
                    MigratedU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);


                ErrorLow = CompareExact( ...
                    MigratedFL,FL,'Low-pass FC');

                ErrorHigh = CompareExact( ...
                    MigratedFH,FH,'High-pass FC');


                MaxErrors.FC = max([ ...
                    MaxErrors.FC,ErrorLow,ErrorHigh]);


                HistoricalFC{session,1}(s,:) = ...
                    single(FL(Mask));

                HistoricalFC{session,2}(s,:) = ...
                    single(FH(Mask));


                Counts.PairedFC = Counts.PairedFC+1;

                Counts.FC = Counts.FC+2;
            end
        end



        %% 5.6.2. Test 9 - Features and subject kernels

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

                F = HistoricalFC{session,direction};


                MigratedF = CurrentTrace.Features{k}{ ...
                    session,direction};


                Error = CompareExact( ...
                    MigratedF,F,'Cohort FC features');


                MaxErrors.Features = max( ...
                    MaxErrors.Features,Error);


                Counts.Features = Counts.Features+1;


                % Historical inline Pearson kernel.
                Ker = corr(double(F'));


                MigratedKer = CurrentTrace.Kernels{ ...
                    k,session,direction};


                Error = CompareExact( ...
                    MigratedKer,Ker,'Subject kernel');


                MaxErrors.Kernels = max( ...
                    MaxErrors.Kernels,Error);


                assert(all(isfinite(Ker(:))));

                assert(max(abs(Ker-Ker.'),[],'all') ...
                    <= Tolerance);

                assert(max(abs(diag(Ker)-1)) ...
                    <= Tolerance);


                KernelEigenvalues = eig( ...
                    (Ker+Ker.')/2);


                assert(min(KernelEigenvalues) ...
                    >= -Tolerance);


                Counts.Kernels = Counts.Kernels+1;



                %% 5.6.3. Test 10 - Behavioral prediction

                Pred = ...
                    GSPTB_KernelRidgeRegression_MultiTarget_Original( ...
                    Ker,B,PredOptsSession);


                HistoricalResults.R2( ...
                    k,:,:,session,direction) = ...
                    reshape(Pred.R2, ...
                    1,NumOuterSplits,NumFactors);


                HistoricalResults.R2_Cova( ...
                    k,:,:,session,direction) = ...
                    reshape(Pred.R2_Cova, ...
                    1,NumOuterSplits,NumFactors);


                HistoricalResults.LambdaOpt( ...
                    k,:,:,session,direction) = ...
                    reshape(Pred.LambdaOpt, ...
                    1,NumOuterSplits,NumFactors);


                ActualR2 = reshape( ...
                    Results.R2(k,:,:,session,direction), ...
                    NumOuterSplits,NumFactors);


                ActualR2Cova = reshape( ...
                    Results.R2_Cova( ...
                    k,:,:,session,direction), ...
                    NumOuterSplits,NumFactors);


                ActualLambda = reshape( ...
                    Results.LambdaOpt( ...
                    k,:,:,session,direction), ...
                    NumOuterSplits,NumFactors);


                Error = CompareExact( ...
                    ActualR2,Pred.R2,'Unadjusted R2');


                MaxErrors.R2 = max( ...
                    MaxErrors.R2,Error);


                Error = CompareTolerance( ...
                    ActualR2Cova,Pred.R2_Cova, ...
                    PredictionTolerance,'Adjusted R2');


                MaxErrors.R2_Cova = max( ...
                    MaxErrors.R2_Cova,Error);


                Error = CompareExact( ...
                    ActualLambda,Pred.LambdaOpt, ...
                    'Selected regularization');


                MaxErrors.LambdaOpt = max( ...
                    MaxErrors.LambdaOpt,Error);


                Counts.R2 = Counts.R2+numel(Pred.R2);

                Counts.R2_Cova = Counts.R2_Cova+ ...
                    numel(Pred.R2_Cova);

                Counts.LambdaOpt = Counts.LambdaOpt+ ...
                    numel(Pred.LambdaOpt);
            end
        end


        fprintf('Historical cutoff %d/%d matched.\n', ...
            k,NumK);
    end



    %% 5.7. Test 11 - Terminal cutoff diagnostics

    % At K = R, both directions span the entire
    % regional signal space. Cross-configuration
    % differences are recorded rather than assumed
    % to be bitwise zero.
    TerminalIndex = find(KValues == R);


    assert(isscalar(TerminalIndex));


    TerminalFeatures = ...
        CurrentTrace.Features{TerminalIndex};


    PredictionFields = {'R2','R2_Cova','LambdaOpt'};


    for session = 1:NumSessions

        Error = CompareTolerance( ...
            TerminalFeatures{session,1}, ...
            TerminalFeatures{session,2}, ...
            Tolerance,'Terminal low/high FC');


        MaxErrors.TerminalFC = max( ...
            MaxErrors.TerminalFC,Error);


        Counts.TerminalFC = Counts.TerminalFC+S;


        for m = 1:numel(PredictionFields)

            Field = PredictionFields{m};


            CompareExact( ...
                Results.(Field)( ...
                TerminalIndex,:,:,session,1), ...
                Results.(Field)( ...
                TerminalIndex,:,:,session,2), ...
                'Terminal low/high prediction');


            Counts.TerminalPrediction = ...
                Counts.TerminalPrediction+1;
        end
    end


    % Store the first configuration as a cross-graph
    % full-spectrum diagnostic reference.
    if c == 1

        TerminalReference.Features = TerminalFeatures;


        for m = 1:numel(PredictionFields)

            Field = PredictionFields{m};


            TerminalReference.(Field) = ...
                Results.(Field)(TerminalIndex,:,:,:,:);
        end

    else

        for session = 1:NumSessions

            for direction = 1:NumDirections

                Difference = max(abs( ...
                    double(TerminalFeatures{ ...
                    session,direction})- ...
                    double(TerminalReference.Features{ ...
                    session,direction})),[],'all');


                MaxErrors.TerminalFC = max( ...
                    MaxErrors.TerminalFC,Difference);
            end
        end


        for m = 1:2

            Field = PredictionFields{m};


            Difference = max(abs( ...
                Results.(Field)(TerminalIndex,:,:,:,:)- ...
                TerminalReference.(Field)), ...
                [],'all','omitnan');


            MaxErrors.TerminalPrediction = max( ...
                MaxErrors.TerminalPrediction,Difference);
        end
    end



    %% 5.8. Test 12 - Saved result structure

    ExpectedMetadata = struct();

    ExpectedMetadata.PropertyIndex = PropertyIndex;

    ExpectedMetadata.AffinityKernel = Current.Kernel;

    ExpectedMetadata.Sparsification = ...
        Current.Sparsification;

    ExpectedMetadata.TargetDensity = ...
        Current.TargetDensity;

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = ...
        Data.SubjectIndices;

    ExpectedMetadata.AffinityParameter = ...
        Current.Parameter;


    MetadataFields = fieldnames(ExpectedMetadata);


    for m = 1:numel(MetadataFields)

        Field = MetadataFields{m};


        assert(isfield(Results,Field));

        assert(isequaln( ...
            Results.(Field),ExpectedMetadata.(Field)));


        Counts.Metadata = Counts.Metadata+1;
    end


    for m = 1:numel(PredictionFields)

        Field = PredictionFields{m};


        assert(isequal( ...
            size(Results.(Field)),ResultDimensions));
    end


    CompareExact(Results.R2, ...
        HistoricalResults.R2,'Saved R2');


    CompareTolerance(Results.R2_Cova, ...
        HistoricalResults.R2_Cova, ...
        PredictionTolerance,'Saved adjusted R2');


    CompareExact(Results.LambdaOpt, ...
        HistoricalResults.LambdaOpt,'Saved LambdaOpt');


    assert(islogical(Results.Completed));

    assert(isequal(size(Results.Completed),[NumK,1]));

    assert(all(Results.Completed));


    assert(isequal(size(Results.Runtime),[NumK,1]));

    assert(all(isfinite(Results.Runtime)));

    assert(all(Results.Runtime >= 0));


    Counts.Archives = Counts.Archives+1;


    fprintf('Configuration validated in %.2f seconds.\n', ...
        toc(ConfigurationTimer));


    % Retain the small result archive for subsequent
    % checkpoint validation, but remove the large trace.
    delete(TraceFile);


    clear Trace CurrentTrace HistoricalU;
    clear HistoricalFC HistoricalResults;
    clear TerminalFeatures Saved Results;
    clear Aff AdjAff L U Eigenvalues;
    clear MigratedU MigratedFL MigratedFH;
    clear FL FH F MigratedF Ker MigratedKer Pred;
end



%% 6. Test 13 - Checkpoint recovery


%% 6.1. Construct synthetic interrupted execution

% Configuration 1 is complete.
% Configuration 2 has completed its first three cutoffs.
% Configuration 3 has not been started.

ResumeIndices = 1:3;


for c = 1:2

    Source = fullfile( ...
        ProductionDir,Configurations(c).OutputFilename);


    Destination = fullfile( ...
        ResumeDir,Configurations(c).OutputFilename);


    copyfile(Source,Destination);
end


PartialFile = fullfile( ...
    ResumeDir,Configurations(2).OutputFilename);


Partial = load(PartialFile, ...
    'Results','PredOpts','Cfg');


Partial.Results.Completed(4:end) = false;

Partial.Results.Runtime(4:end) = NaN;


for m = 1:numel(PredictionFields)

    Field = PredictionFields{m};


    Partial.Results.(Field)(4:end,:,:,:,:) = NaN;
end


save(PartialFile,'-struct','Partial','-v7.3');


ResumeOpts = ExecutionOpts;

ResumeOpts.DataDirSave = ResumeDir;

ResumeOpts.Resume = true;

ResumeOpts.AffinityIndices = ResumeIndices;



%% 6.2. Resume execution

RunProductionScript(ScriptFile,ResumeOpts);


ResumeTraceFile = fullfile( ...
    ResumeDir,'Layer4_ValidationTrace.mat');


ResumeLoaded = load( ...
    ResumeTraceFile,'ValidationTrace');


ResumeTrace = ResumeLoaded.ValidationTrace;


clear ResumeLoaded;


RecoveredCutoffs = 0;

RecoveredKernels = 0;

RecoveredPredictionValues = 0;


for c = ResumeIndices

    Original = load(fullfile( ...
        ProductionDir,Configurations(c).OutputFilename));


    Recovered = load(fullfile( ...
        ResumeDir,Configurations(c).OutputFilename));


    assert(isequaln(Original.Cfg,Recovered.Cfg));

    assert(isequaln(Original.PredOpts,Recovered.PredOpts));


    for m = 1:numel(PredictionFields)

        Field = PredictionFields{m};


        CompareExact( ...
            Recovered.Results.(Field), ...
            Original.Results.(Field), ...
            'Recovered prediction array');


        RecoveredPredictionValues = ...
            RecoveredPredictionValues+ ...
            numel(Original.Results.(Field));
    end


    assert(all(Recovered.Results.Completed));


    if c == 1

        CompareExact(Recovered.Results.Runtime, ...
            Original.Results.Runtime, ...
            'Completed configuration runtime');


        ExpectedNew = 0;

    elseif c == 2

        CompareExact(Recovered.Results.Runtime(1:3), ...
            Original.Results.Runtime(1:3), ...
            'Preserved partial runtime');


        ExpectedNew = 2;

    else

        ExpectedNew = NumK;
    end


    T = ResumeTrace.AffinityGraphs.( ...
        Configurations(c).Label);


    ActualNew = nnz(~cellfun(@isempty,T.Features));

    ActualKernels = nnz(~cellfun(@isempty,T.Kernels));


    assert(ActualNew == ExpectedNew);

    assert(ActualKernels == 4*ExpectedNew);


    RecoveredCutoffs = RecoveredCutoffs+ActualNew;

    RecoveredKernels = RecoveredKernels+ActualKernels;
end


assert(RecoveredCutoffs == 7);

assert(RecoveredKernels == 28);


clear ResumeTrace T;



%% 6.3. Verify fully completed rerun

Before = cell(numel(ResumeIndices),1);


for c = ResumeIndices

    Before{c} = load(fullfile( ...
        ResumeDir,Configurations(c).OutputFilename));
end


RunProductionScript(ScriptFile,ResumeOpts);


for c = ResumeIndices

    After = load(fullfile( ...
        ResumeDir,Configurations(c).OutputFilename));


    assert(isequaln(Before{c},After), ...
        'Completed result archive changed on rerun.');
end


Rerun = load(ResumeTraceFile,'ValidationTrace');


for c = ResumeIndices

    T = Rerun.ValidationTrace.AffinityGraphs.( ...
        Configurations(c).Label);


    assert(all(cellfun(@isempty,T.Features)));

    assert(all(cellfun(@isempty,T.Kernels(:))));
end


clear Before After Rerun T;



%% 7. Test 14 - Incompatible checkpoint rejection

ReferenceFile = fullfile( ...
    ProductionDir,Configurations(1).OutputFilename);


InvalidFile = fullfile( ...
    InvalidDir,Configurations(1).OutputFilename);


Reference = load(ReferenceFile);


InvalidOpts = ExecutionOpts;

InvalidOpts.DataDirSave = InvalidDir;

InvalidOpts.AffinityIndices = 1;

InvalidOpts.Resume = true;


InvalidCases = { ...
    'Scrubbing threshold', ...
    'Regularization grid', ...
    'Affinity kernel', ...
    'Sparsification method', ...
    'Target density', ...
    'Affinity parameter', ...
    'Prediction dimensions', ...
    'Noncontiguous completion', ...
    'Resume disabled'};


ExpectedMessages = { ...
    'Checkpoint configuration differs', ...
    'Checkpoint prediction settings differ', ...
    'Checkpoint metadata differs', ...
    'Checkpoint metadata differs', ...
    'Checkpoint metadata differs', ...
    'Checkpoint metadata differs', ...
    'Unexpected checkpoint dimensions', ...
    'Checkpoint completion sequence is inconsistent', ...
    'Output file already exists'};


NumRejected = 0;


for i = 1:numel(InvalidCases)

    Bad = Reference;

    CurrentOpts = InvalidOpts;


    switch i

        case 1

            Bad.Cfg.Data.ScrubbingThreshold = ...
                Bad.Cfg.Data.ScrubbingThreshold+0.1;

        case 2

            Bad.PredOpts.Lambda(1) = ...
                2*Bad.PredOpts.Lambda(1);

        case 3

            Bad.Results.AffinityKernel = 'cosine';

        case 4

            Bad.Results.Sparsification = 'mst';

        case 5

            Bad.Results.TargetDensity = 0.2;

        case 6

            Bad.Results.AffinityParameter = 2;

        case 7

            Bad.Results.R2 = ...
                Bad.Results.R2(1:end-1,:,:,:,:);

        case 8

            Bad.Results.Completed(2) = false;

        case 9

            CurrentOpts.Resume = false;
    end


    save(InvalidFile,'-struct','Bad','-v7.3');


    Rejected = false;


    try

        RunProductionScript(ScriptFile,CurrentOpts);

    catch ME

        assert(contains( ...
            ME.message,ExpectedMessages{i}), ...
            'Unexpected checkpoint error: %s',ME.message);


        Rejected = true;
    end


    assert(Rejected, ...
        'Invalid checkpoint accepted: %s.', ...
        InvalidCases{i});


    NumRejected = NumRejected+1;


    fprintf('Correctly rejected: %s\n',InvalidCases{i});
end



%% 8. Global validation counts

ExpectedGraphs = S*NumConfigurations;

ExpectedPairedFC = ...
    S*NumConfigurations*NumK*NumSessions;

ExpectedKernels = ...
    NumConfigurations*NumK*NumSessions*NumDirections;

ExpectedPredictionValues = ...
    ExpectedKernels*NumOuterSplits*NumFactors;


assert(Counts.Initialization == NumConfigurations);

assert(Counts.Structural == ExpectedGraphs);

assert(Counts.Affinity == ExpectedGraphs);

assert(Counts.AffinityInfo == ExpectedGraphs);

assert(Counts.Sparsification == ExpectedGraphs);

assert(Counts.SparsificationInfo == ExpectedGraphs);

assert(Counts.GraphDiagnostics == ExpectedGraphs);

assert(Counts.Laplacian == ExpectedGraphs);

assert(Counts.Harmonics == ExpectedGraphs);

assert(Counts.Eigenvalues == ExpectedGraphs);

assert(Counts.SpectralDiagnostics == ExpectedGraphs);


assert(Counts.PairedFC == ExpectedPairedFC);

assert(Counts.FC == 2*ExpectedPairedFC);

assert(Counts.Features == ExpectedKernels);

assert(Counts.Kernels == ExpectedKernels);


assert(Counts.R2 == ExpectedPredictionValues);

assert(Counts.R2_Cova == ExpectedPredictionValues);

assert(Counts.LambdaOpt == ExpectedPredictionValues);


assert(Counts.TerminalFC == ...
    NumConfigurations*NumSessions*S);

assert(Counts.TerminalPrediction == ...
    NumConfigurations*NumSessions*3);


assert(Counts.Metadata == 8*NumConfigurations);

assert(Counts.Archives == NumConfigurations);


assert(NumRejected == numel(InvalidCases));



%% 9. Final validation report


%% 9.1. Test outcomes

fprintf('\n========================================\n');

fprintf('Layer 4 integration validation summary\n');

fprintf('========================================\n');


fprintf('Test 1: Shared initialization - PASSED\n');

fprintf('Test 2: Native structural matrices - PASSED\n');

fprintf('Test 3: Affinity computation - PASSED\n');

fprintf('Test 4: Sparsification - PASSED\n');

fprintf('Test 5: Graph diagnostics - PASSED\n');

fprintf('Test 6: Normalized Laplacian - PASSED\n');

fprintf('Test 7: Harmonics and eigenvalues - PASSED\n');

fprintf('Test 8: Individual filtered FC - PASSED\n');

fprintf('Test 9: Features and kernels - PASSED\n');

fprintf('Test 10: Behavioral prediction - PASSED\n');

fprintf('Test 11: Terminal cutoff diagnostics - PASSED\n');

fprintf('Test 12: Saved result structure - PASSED\n');

fprintf('Test 13: Checkpoint recovery - PASSED\n');

fprintf('Test 14: Invalid checkpoints - PASSED\n');



%% 9.2. Comparison counts

fprintf('\nComparison counts:\n');


Fields = fieldnames(Counts);


for i = 1:numel(Fields)

    Field = Fields{i};


    fprintf('%s: %d\n',Field,Counts.(Field));
end


fprintf('Total scalar prediction comparisons: %d\n', ...
    Counts.R2+Counts.R2_Cova+Counts.LambdaOpt);



%% 9.3. Numerical discrepancies

fprintf('\nMaximum numerical discrepancies:\n');


Fields = fieldnames(MaxErrors);


for i = 1:numel(Fields)

    Field = Fields{i};


    fprintf('%s: %.12g\n',Field,MaxErrors.(Field));
end



%% 9.4. Affinity graph diagnostics

fprintf('\nConfiguration-specific graph diagnostics:\n');


disp(struct2table(GraphSummary));



%% 9.5. Checkpoint validation

fprintf('\nCheckpoint validation:\n');

fprintf('Recovered cutoffs: %d\n',RecoveredCutoffs);

fprintf('Recovered kernels: %d\n',RecoveredKernels);

fprintf('Compared prediction values: %d\n', ...
    RecoveredPredictionValues);

fprintf('Rejected incompatible checkpoints: %d/%d\n', ...
    NumRejected,numel(InvalidCases));



%% 9.6. Runtime and cleanup

fprintf('\nMigrated production runtime: %.2f seconds\n', ...
    sum(ProductionRuntime));

fprintf('Total validation runtime: %.2f seconds\n', ...
    toc(ValidationTimer));


clear CleanupObject;


assert(~isfolder(TemporaryDir));


fprintf('Temporary output files removed.\n');


fprintf('\nAll 14 Layer 4 integration tests passed.\n');



%% Local functions


function RunProductionScript(ScriptFile,ExecutionOpts)
% Execute the production script in an isolated
% function workspace.

    run(ScriptFile);
end



function Error = CompareExact(Actual,Expected,Label)
% Require identical dimensions, classes and values.

    assert(isequal(size(Actual),size(Expected)), ...
        '%s: dimensions differ.',Label);


    assert(strcmp(class(Actual),class(Expected)), ...
        '%s: numerical classes differ.',Label);


    assert(isequaln(Actual,Expected), ...
        '%s: numerical values differ.',Label);


    Error = 0;
end



function Error = CompareTolerance( ...
    Actual,Expected,Tolerance,Label)
% Compare numerical arrays with matching nonfinite
% entries and a specified absolute tolerance.

    assert(isequal(size(Actual),size(Expected)), ...
        '%s: dimensions differ.',Label);


    assert(strcmp(class(Actual),class(Expected)), ...
        '%s: numerical classes differ.',Label);


    assert(isequal(isnan(Actual),isnan(Expected)), ...
        '%s: NaN positions differ.',Label);


    assert(isequal(isinf(Actual),isinf(Expected)), ...
        '%s: Inf positions differ.',Label);


    Finite = isfinite(Actual);


    assert(isequaln( ...
        Actual(~Finite),Expected(~Finite)), ...
        '%s: nonfinite values differ.',Label);


    if any(Finite(:))

        Error = max(abs( ...
            double(Actual(Finite))- ...
            double(Expected(Finite))));

    else

        Error = 0;
    end


    assert(Error <= Tolerance, ...
        '%s: maximum discrepancy %.12g exceeds %.12g.', ...
        Label,Error,Tolerance);
end



function Splits = CreateReducedSplits( ...
    FamilyKernel,NumOuter,NumInner)
% Construct deterministic family-aware outer and
% inner prediction partitions for the reduced cohort.

    S = size(FamilyKernel,1);


    assert(isequal(size(FamilyKernel),[S,S]));

    assert(isequal(FamilyKernel,FamilyKernel.'));

    assert(all(diag(FamilyKernel) == 1));


    FamilyGraph = graph(logical( ...
        FamilyKernel-eye(S)));


    FamilyID = conncomp(FamilyGraph);

    Families = unique(FamilyID);

    NumFamilies = numel(Families);


    Members = cell(NumFamilies,1);


    for f = 1:NumFamilies

        Members{f} = find(FamilyID == Families(f));

        Members{f} = Members{f}(:)';
    end


    Splits.leftout = cell(1,NumOuter);

    Splits.tt = cell(1,NumOuter);

    Splits.test = cell(1,NumOuter);

    Splits.train = cell(1,NumOuter);


    TargetTest = round(0.2*S);


    for no = 1:NumOuter

        FamilyOrder = randperm(NumFamilies);


        OuterTest = [];

        Selected = false(NumFamilies,1);


        for i = 1:NumFamilies

            f = FamilyOrder(i);


            OuterTest = [OuterTest,Members{f}];

            Selected(f) = true;


            if numel(OuterTest) >= TargetTest

                break;
            end
        end


        OuterTest = sort(OuterTest);

        OuterTrain = setdiff(1:S,OuterTest);


        assert(isempty(intersect( ...
            OuterTrain,OuterTest)));

        assert(isequal(sort([OuterTrain,OuterTest]), ...
            1:S));

        assert(all(FamilyKernel( ...
            OuterTrain,OuterTest) == 0,'all'));


        Splits.leftout{no} = OuterTest;

        Splits.tt{no} = OuterTrain;


        Remaining = find(~Selected);


        Remaining = Remaining( ...
            randperm(numel(Remaining)));


        FoldMembers = cell(1,NumInner);

        FoldSizes = zeros(1,NumInner);


        for i = 1:numel(Remaining)

            f = Remaining(i);


            [~,Fold] = min(FoldSizes);


            FoldMembers{Fold} = [ ...
                FoldMembers{Fold},Members{f}];


            FoldSizes(Fold) = ...
                numel(FoldMembers{Fold});
        end


        Splits.test{no} = cell(1,NumInner);

        Splits.train{no} = cell(1,NumInner);


        for ni = 1:NumInner

            InnerTest = sort(FoldMembers{ni});

            InnerTrain = setdiff(OuterTrain,InnerTest);


            assert(~isempty(InnerTest));

            assert(~isempty(InnerTrain));


            assert(isempty(intersect( ...
                InnerTrain,InnerTest)));

            assert(isequal(sort([InnerTrain,InnerTest]), ...
                OuterTrain));

            assert(all(FamilyKernel( ...
                InnerTrain,InnerTest) == 0,'all'));


            Splits.test{no}{ni} = InnerTest;

            Splits.train{no}{ni} = InnerTrain;
        end


        assert(isequal( ...
            sort([Splits.test{no}{:}]),OuterTrain));
    end
end



function RemoveTemporaryDirectory(Directory)
% Remove temporary validation outputs.

    if isfolder(Directory)

        rmdir(Directory,'s');
    end
end