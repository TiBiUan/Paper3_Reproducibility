% Validate_Layer5
%
% Description:
%   Integration validation of Paper 3 - Layer 5:
%   Graph shift operators and diffusion embeddings.
%
%   Compares the migrated production pipeline against
%   the historical numerical implementation using
%   empirical HCP data and reduced prediction settings.
%
%   Seven graph operator configurations are examined:
%
%       1. Unnormalized Laplacian
%       2. Symmetric normalized Laplacian
%       3. Adjacency
%       4. Modularity
%       5. Symmetric diffusion, alpha = 0
%       6. Symmetric diffusion, alpha = 0.5
%       7. Symmetric diffusion, alpha = 1
%
% Notes:
%   - Consolidated input loaders are shared between
%     the migrated and historical pathways.
%   - Native structural precision is retained.
%   - Historical numerical functions are used for
%     graph operators, harmonic extraction, filtered
%     FC and behavioral prediction.
%   - Historical Pearson kernels are computed inline.
%   - Independent mathematical checks are performed
%     for all seven graph operators.
%   - The theoretical relationship between normalized
%     Laplacian and diffusion harmonics at alpha = 0
%     is examined explicitly.
%   - Configurations are validated sequentially to
%     limit memory consumption.
%   - Temporary outputs are removed after validation.
%   - Full-cohort production results are not modified.
%
% Dependencies:
%   Script_Layer5
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeGraphOperator_Original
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
    RepositoryRoot,'scripts','Script_Layer5.m');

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



%% 3. Historical graph operator configurations

GSONames = { ...
    'laplacian', ...
    'normalized', ...
    'adjacency', ...
    'modularity', ...
    'diffusion', ...
    'diffusion', ...
    'diffusion'};


AlphaLevels = [0,0,0,0,0,0.5,1];


GSOLabels = { ...
    'Laplacian', ...
    'Normalized', ...
    'Adjacency', ...
    'Modularity', ...
    'Diffusion_0', ...
    'Diffusion_05', ...
    'Diffusion_1'};


GSOOrders = { ...
    'ascend', ...
    'ascend', ...
    'descend', ...
    'descend', ...
    'descend', ...
    'descend', ...
    'descend'};


NumConfigurations = numel(GSONames);


assert(NumConfigurations == 7);


ResultDimensions = [ ...
    NumK,NumOuterSplits,NumFactors, ...
    NumSessions,NumDirections];


PredictionFields = {'R2','R2_Cova','LambdaOpt'};



%% 4. Validation summary and counters

fprintf('\nPaper 3 - Layer 5 integration validation\n');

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

Counts.Operators = 0;

Counts.OperatorInfo = 0;

Counts.OperatorDefinitions = 0;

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

MaxErrors.Operators = 0;

MaxErrors.OperatorDefinitions = 0;

MaxErrors.Harmonics = 0;

MaxErrors.Eigenvalues = 0;

MaxErrors.FC = 0;

MaxErrors.Features = 0;

MaxErrors.Kernels = 0;

MaxErrors.R2 = 0;

MaxErrors.R2_Cova = 0;

MaxErrors.LambdaOpt = 0;

MaxErrors.Symmetry = 0;

MaxErrors.Orthogonality = 0;

MaxErrors.Reconstruction = 0;

MaxErrors.EigenResidual = 0;

MaxErrors.TerminalFC = 0;

MaxErrors.TerminalPrediction = 0;


OperatorSummary = struct([]);

ProductionRuntime = zeros(NumConfigurations,1);


TerminalReference = [];

NormalizedReference = [];

DiffusionReference = [];



%% 5. Configuration-wise integration validation

for gso = 1:NumConfigurations

    ConfigurationTimer = tic;


    CurrentMethod = GSONames{gso};

    CurrentAlpha = AlphaLevels(gso);

    CurrentLabel = GSOLabels{gso};

    CurrentOrder = GSOOrders{gso};


    fprintf('\n========================================\n');

    fprintf('Configuration %d/%d: %s\n', ...
        gso,NumConfigurations,CurrentLabel);

    fprintf('========================================\n');



    %% 5.1. Execute migrated production script

    CurrentOpts = ExecutionOpts;

    CurrentOpts.GSOIndices = gso;


    ProductionTimer = tic;


    RunProductionScript(ScriptFile,CurrentOpts);


    ProductionRuntime(gso) = toc(ProductionTimer);


    OutputFile = fullfile(ProductionDir, ...
        sprintf('Paper3_GSO_%s.mat',CurrentLabel));


    TraceFile = fullfile( ...
        ProductionDir,'Layer5_ValidationTrace.mat');


    assert(isfile(OutputFile));

    assert(isfile(TraceFile));


    Saved = load(OutputFile, ...
        'Results','PredOpts','Cfg');


    LoadedTrace = load(TraceFile,'ValidationTrace');


    Trace = LoadedTrace.ValidationTrace;


    CurrentTrace = ...
        Trace.Operators.(CurrentLabel);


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


    assert(isequal(Trace.GSONames,GSONames));

    assert(isequal(Trace.AlphaLevels,AlphaLevels));

    assert(isequal(Trace.GSOLabels,GSOLabels));

    assert(isequal(Trace.GSOOrders,GSOOrders));

    assert(isequal(Trace.GSOIndices,gso));


    assert(strcmp(CurrentTrace.Method,CurrentMethod));

    assert(CurrentTrace.Alpha == CurrentAlpha);

    assert(strcmp(CurrentTrace.Order,CurrentOrder));


    Counts.Initialization = ...
        Counts.Initialization+1;



    %% 5.3. Test 2 - Native structural matrices

    for s = 1:S

        CompareExact(Trace.Adj{s},Adj{s}, ...
            'Native structural matrix');


        Counts.Structural = Counts.Structural+1;
    end



    %% 5.4. Historical operator and harmonic construction

    HistoricalU = cell(S,1);


    MinEigenvalue = nan(S,1);

    MaxEigenvalue = nan(S,1);

    SymmetryErrors = nan(S,1);

    OrthogonalityErrors = nan(S,1);

    ReconstructionErrors = nan(S,1);

    EigenResiduals = nan(S,1);


    for s = 1:S

        A = Adj{s};



        %% 5.4.1. Test 3 - Historical graph operators

        [G,Info] = ...
            GSPTB_ComputeGraphOperator_Original( ...
            A,CurrentMethod,CurrentAlpha);


        Error = CompareExact( ...
            CurrentTrace.G{s},G,'Graph operator');


        MaxErrors.Operators = max( ...
            MaxErrors.Operators,Error);


        assert(isequaln(CurrentTrace.Info{s},Info));


        assert(strcmp(Info.Method,CurrentMethod));

        assert(Info.Alpha == CurrentAlpha);

        assert(strcmp(Info.Order,CurrentOrder));


        assert(isreal(G));

        assert(all(isfinite(G(:))));

        assert(isequal(G,G.'));


        Counts.Operators = Counts.Operators+1;

        Counts.OperatorInfo = Counts.OperatorInfo+1;



        %% 5.4.2. Test 4 - Independent operator definitions

        % Use double precision for independent
        % mathematical verification.
        Ad = double(A);

        Ad = (Ad+Ad.')/2;


        d = sum(Ad,2);


        if isa(A,'single') || isa(G,'single')

            CurrentTolerance = 1e-5;

        else

            CurrentTolerance = Tolerance;
        end


        DegreeError = norm(double(Info.Degree)-d)/ ...
            max(1,norm(d));


        assert(DegreeError <= CurrentTolerance);


        switch CurrentMethod

            case 'laplacian'

                ExpectedG = diag(d)-Ad;


            case 'normalized'

                assert(all(d > 0));


                DInvSqrt = diag(1./sqrt(d));


                ExpectedG = ...
                    eye(R)-DInvSqrt*Ad*DInvSqrt;


            case 'adjacency'

                ExpectedG = Ad;


            case 'modularity'

                assert(sum(d) > 0);


                ExpectedG = Ad-(d*d.')/sum(d);


            case 'diffusion'

                assert(all(d > 0));


                DAlpha = diag(d.^(-CurrentAlpha));


                W = DAlpha*Ad*DAlpha;


                q = sum(W,2);


                assert(all(q > 0));


                QInvSqrt = diag(1./sqrt(q));


                ExpectedG = QInvSqrt*W*QInvSqrt;


                DiffusionDegreeError = norm( ...
                    double(Info.DiffusionDegree)-q)/ ...
                    max(1,norm(q));


                assert(DiffusionDegreeError ...
                    <= CurrentTolerance);


                ExpectedScale = 1./sqrt(q);


                ScaleError = norm( ...
                    double(Info.RightEigenvectorScale)- ...
                    ExpectedScale)/ ...
                    max(1,norm(ExpectedScale));


                assert(ScaleError <= CurrentTolerance);


                % Verify the stationary eigenvector
                % of the symmetric diffusion operator.
                StationaryVector = sqrt(q);


                StationaryError = norm( ...
                    double(G)*StationaryVector- ...
                    StationaryVector)/ ...
                    norm(StationaryVector);


                assert(StationaryError ...
                    <= CurrentTolerance);
        end


        DefinitionError = norm( ...
            double(G)-ExpectedG,'fro')/ ...
            max(1,norm(ExpectedG,'fro'));


        assert(DefinitionError <= CurrentTolerance);


        MaxErrors.OperatorDefinitions = max( ...
            MaxErrors.OperatorDefinitions, ...
            DefinitionError);


        Counts.OperatorDefinitions = ...
            Counts.OperatorDefinitions+1;



        %% 5.4.3. Test 5 - Harmonics and eigenvalues

        [U,Eigenvalues] = ...
            GSPTB_ComputeSortedHarmonics_Original( ...
            G,Info.Order);


        HistoricalU{s} = U;


        Error = CompareExact( ...
            CurrentTrace.U{s},U,'Harmonic basis');


        MaxErrors.Harmonics = max( ...
            MaxErrors.Harmonics,Error);


        Error = CompareExact( ...
            CurrentTrace.Lambda{s},Eigenvalues, ...
            'Ordered eigenvalues');


        MaxErrors.Eigenvalues = max( ...
            MaxErrors.Eigenvalues,Error);


        assert(isreal(U));

        assert(isreal(Eigenvalues));

        assert(all(isfinite(U(:))));

        assert(all(isfinite(Eigenvalues(:))));


        Counts.Harmonics = Counts.Harmonics+1;

        Counts.Eigenvalues = Counts.Eigenvalues+1;



        %% 5.4.4. Test 6 - Spectral diagnostics

        Gd = double(G);

        Ud = double(U);

        Ed = double(Eigenvalues(:));


        if isa(U,'single') || ...
                isa(Eigenvalues,'single')

            CurrentTolerance = 1e-5;
        end


        if strcmp(CurrentOrder,'ascend')

            assert(all(diff(Ed) >= -CurrentTolerance));

        else

            assert(all(diff(Ed) <= CurrentTolerance));
        end


        SymmetryErrors(s) = norm(Gd-Gd.','fro')/ ...
            max(1,norm(Gd,'fro'));


        OrthogonalityErrors(s) = ...
            norm(Ud.'*Ud-eye(R),'fro')/sqrt(R);


        ReconstructionErrors(s) = norm( ...
            Gd-Ud*diag(Ed)*Ud.','fro')/ ...
            max(1,norm(Gd,'fro'));


        EigenResiduals(s) = norm( ...
            Gd*Ud-Ud.*Ed.','fro')/ ...
            max(1,norm(Gd,'fro'));


        assert(SymmetryErrors(s) ...
            <= CurrentTolerance);

        assert(OrthogonalityErrors(s) ...
            <= CurrentTolerance);

        assert(ReconstructionErrors(s) ...
            <= CurrentTolerance);

        assert(EigenResiduals(s) ...
            <= CurrentTolerance);


        MinEigenvalue(s) = min(Ed);

        MaxEigenvalue(s) = max(Ed);


        switch CurrentMethod

            case 'laplacian'

                assert(min(Ed) >= -CurrentTolerance);

                assert(abs(Ed(1)) <= CurrentTolerance);


                NullError = norm(Gd*ones(R,1))/ ...
                    max(1,norm(Gd,'fro')*sqrt(R));


                assert(NullError <= CurrentTolerance);


            case 'normalized'

                assert(min(Ed) >= -CurrentTolerance);

                assert(max(Ed) <= 2+CurrentTolerance);

                assert(abs(Ed(1)) <= CurrentTolerance);


                NullVector = sqrt(d);


                NullError = norm(Gd*NullVector)/ ...
                    norm(NullVector);


                assert(NullError <= CurrentTolerance);


            case 'adjacency'

                % No positive-semidefiniteness
                % requirement is imposed.


            case 'modularity'

                % The constant vector belongs to
                % the null space.
                NullError = norm(Gd*ones(R,1))/ ...
                    max(1,norm(Gd,'fro')*sqrt(R));


                assert(NullError <= CurrentTolerance);


            case 'diffusion'

                assert(min(Ed) >= -1-CurrentTolerance);

                assert(max(Ed) <= 1+CurrentTolerance);

                assert(abs(Ed(1)-1) <= CurrentTolerance);
        end


        Counts.SpectralDiagnostics = ...
            Counts.SpectralDiagnostics+1;
    end


    MaxErrors.Symmetry = max( ...
        MaxErrors.Symmetry,max(SymmetryErrors));

    MaxErrors.Orthogonality = max( ...
        MaxErrors.Orthogonality, ...
        max(OrthogonalityErrors));

    MaxErrors.Reconstruction = max( ...
        MaxErrors.Reconstruction, ...
        max(ReconstructionErrors));

    MaxErrors.EigenResidual = max( ...
        MaxErrors.EigenResidual,max(EigenResiduals));



    %% 5.5. Configuration-level spectral summary

    OperatorSummary(gso).Label = CurrentLabel;

    OperatorSummary(gso).MinEigenvalue = ...
        min(MinEigenvalue);

    OperatorSummary(gso).MaxEigenvalue = ...
        max(MaxEigenvalue);

    OperatorSummary(gso).MaxSymmetryError = ...
        max(SymmetryErrors);

    OperatorSummary(gso).MaxOrthogonalityError = ...
        max(OrthogonalityErrors);

    OperatorSummary(gso).MaxReconstructionError = ...
        max(ReconstructionErrors);

    OperatorSummary(gso).MaxEigenResidual = ...
        max(EigenResiduals);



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



        %% 5.6.1. Test 7 - Individual filtered FC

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



        %% 5.6.2. Test 8 - Features and subject kernels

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



                %% 5.6.3. Test 9 - Behavioral prediction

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



    %% 5.7. Test 10 - Terminal cutoff diagnostics

    TerminalIndex = find(KValues == R);


    assert(isscalar(TerminalIndex));


    TerminalFeatures = ...
        CurrentTrace.Features{TerminalIndex};


    for session = 1:NumSessions

        CompareExact( ...
            TerminalFeatures{session,1}, ...
            TerminalFeatures{session,2}, ...
            'Terminal low/high FC');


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


    % Compare full-spectrum results across operators
    % as a numerical diagnostic.
    if gso == 1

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


            Difference = DiagnosticDifference( ...
                Results.(Field)(TerminalIndex,:,:,:,:), ...
                TerminalReference.(Field));


            MaxErrors.TerminalPrediction = max( ...
                MaxErrors.TerminalPrediction,Difference);
        end
    end



    %% 5.8. Test 11 - Saved result structure

    ExpectedMetadata = struct();

    ExpectedMetadata.PropertyIndex = PropertyIndex;

    ExpectedMetadata.GraphShiftOperator = ...
        CurrentMethod;

    ExpectedMetadata.Alpha = CurrentAlpha;

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = ...
        Data.SubjectIndices;

    ExpectedMetadata.EigenvalueOrder = CurrentOrder;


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



    %% 5.9. Retain references for diffusion equivalence

    if gso == 2

        NormalizedReference.G = CurrentTrace.G;

        NormalizedReference.U = CurrentTrace.U;

        NormalizedReference.Lambda = ...
            CurrentTrace.Lambda;

        NormalizedReference.Features = ...
            CurrentTrace.Features;

        NormalizedReference.Kernels = ...
            CurrentTrace.Kernels;

        NormalizedReference.Results = Results;

    elseif gso == 5

        DiffusionReference.G = CurrentTrace.G;

        DiffusionReference.U = CurrentTrace.U;

        DiffusionReference.Lambda = ...
            CurrentTrace.Lambda;

        DiffusionReference.Features = ...
            CurrentTrace.Features;

        DiffusionReference.Kernels = ...
            CurrentTrace.Kernels;

        DiffusionReference.Results = Results;
    end


    fprintf('Configuration validated in %.2f seconds.\n', ...
        toc(ConfigurationTimer));


    delete(TraceFile);


    clear Trace CurrentTrace HistoricalU;
    clear HistoricalFC HistoricalResults;
    clear TerminalFeatures Saved Results;
    clear G Info U Eigenvalues;
    clear Gd Ud Ed ExpectedG;
    clear MigratedU MigratedFL MigratedFH;
    clear FL FH F MigratedF Ker MigratedKer Pred;
end



%% 6. Test 12 - Normalized/diffusion equivalence


%% 6.1. Initialization

assert(~isempty(NormalizedReference));

assert(~isempty(DiffusionReference));


Equivalence = struct();

Equivalence.Operator = 0;

Equivalence.Eigenvalues = 0;

Equivalence.Projectors = 0;

Equivalence.SeparatedProjectors = 0;

Equivalence.Features = 0;

Equivalence.Kernels = 0;

Equivalence.R2 = 0;

Equivalence.R2_Cova = 0;

Equivalence.LambdaMismatches = 0;

Equivalence.PredictionNaNMismatches = 0;


NumOperatorPairs = 0;

NumEigenvaluePairs = 0;

NumProjectorPairs = 0;

NumSeparatedProjectors = 0;

NumAmbiguousProjectors = 0;



%% 6.2. Operator and eigenvalue equivalence

for s = 1:S

    L = double(NormalizedReference.G{s});

    G = double(DiffusionReference.G{s});


    UL = double(NormalizedReference.U{s});

    UG = double(DiffusionReference.U{s});


    EL = double(NormalizedReference.Lambda{s}(:));

    EG = double(DiffusionReference.Lambda{s}(:));


    if isa(Adj{s},'single') || ...
            isa(NormalizedReference.G{s},'single') || ...
            isa(DiffusionReference.G{s},'single') || ...
            isa(NormalizedReference.U{s},'single') || ...
            isa(DiffusionReference.U{s},'single')

        CurrentTolerance = 1e-5;

    else

        CurrentTolerance = Tolerance;
    end


    % L_norm + G_diffusion(alpha=0) = I.
    OperatorError = norm(L+G-eye(R),'fro')/sqrt(R);


    assert(OperatorError <= CurrentTolerance);


    Equivalence.Operator = max( ...
        Equivalence.Operator,OperatorError);


    NumOperatorPairs = NumOperatorPairs+1;


    % Ascending Laplacian and descending diffusion
    % eigenvalues should be complementary.
    EigenvalueError = max(abs(EL+EG-1));


    assert(EigenvalueError <= CurrentTolerance);


    Equivalence.Eigenvalues = max( ...
        Equivalence.Eigenvalues,EigenvalueError);


    NumEigenvaluePairs = NumEigenvaluePairs+1;



    %% 6.3. Spectral projector equivalence

    for k = 1:NumK

        K = KValues(k);


        for direction = 1:NumDirections

            if direction == 1

                Indices = 1:K;

                Boundary = K;

            else

                Indices = R-K+1:R;

                Boundary = R-K;
            end


            PL = UL(:,Indices)*UL(:,Indices).';

            PG = UG(:,Indices)*UG(:,Indices).';


            ProjectorError = ...
                norm(PL-PG,'fro')/sqrt(K);


            Equivalence.Projectors = max( ...
                Equivalence.Projectors,ProjectorError);


            NumProjectorPairs = NumProjectorPairs+1;


            if K == R

                % The full-space projector is unique.
                assert(ProjectorError ...
                    <= 10*CurrentTolerance);


                NumSeparatedProjectors = ...
                    NumSeparatedProjectors+1;


                Equivalence.SeparatedProjectors = max( ...
                    Equivalence.SeparatedProjectors, ...
                    ProjectorError);


                continue;
            end


            % A cutoff inside a repeated or nearly
            % repeated eigenspace does not uniquely
            % define a spectral projector.
            GapL = abs(EL(Boundary+1)-EL(Boundary));

            GapG = abs(EG(Boundary+1)-EG(Boundary));


            Gap = min(GapL,GapG);


            if Gap > 100*CurrentTolerance

                % Gap-dependent numerical tolerance.
                Perturbation = norm(L+G-eye(R),2);


                ProjectorTolerance = max( ...
                    10*CurrentTolerance, ...
                    10*Perturbation/Gap);


                assert(ProjectorError ...
                    <= ProjectorTolerance);


                NumSeparatedProjectors = ...
                    NumSeparatedProjectors+1;


                Equivalence.SeparatedProjectors = max( ...
                    Equivalence.SeparatedProjectors, ...
                    ProjectorError);

            else

                NumAmbiguousProjectors = ...
                    NumAmbiguousProjectors+1;
            end
        end
    end
end


assert(NumOperatorPairs == S);

assert(NumEigenvaluePairs == S);

assert(NumProjectorPairs == ...
    S*NumK*NumDirections);

assert(NumSeparatedProjectors+ ...
    NumAmbiguousProjectors == NumProjectorPairs);



%% 6.4. Downstream equivalence diagnostics

NumEquivalentFeaturePairs = 0;

NumEquivalentKernelPairs = 0;


for k = 1:NumK

    for session = 1:NumSessions

        for direction = 1:NumDirections

            FL = NormalizedReference.Features{k}{ ...
                session,direction};

            FG = DiffusionReference.Features{k}{ ...
                session,direction};


            Difference = max(abs( ...
                double(FL)-double(FG)),[],'all');


            Equivalence.Features = max( ...
                Equivalence.Features,Difference);


            NumEquivalentFeaturePairs = ...
                NumEquivalentFeaturePairs+1;


            KL = NormalizedReference.Kernels{ ...
                k,session,direction};

            KG = DiffusionReference.Kernels{ ...
                k,session,direction};


            Difference = max(abs(KL-KG),[],'all');


            Equivalence.Kernels = max( ...
                Equivalence.Kernels,Difference);


            NumEquivalentKernelPairs = ...
                NumEquivalentKernelPairs+1;
        end
    end
end


for m = 1:2

    Field = PredictionFields{m};


    PL = NormalizedReference.Results.(Field);

    PG = DiffusionReference.Results.(Field);


    Equivalence.(Field) = ...
        DiagnosticDifference(PL,PG);


    Equivalence.PredictionNaNMismatches = ...
        Equivalence.PredictionNaNMismatches+ ...
        nnz(xor(isnan(PL),isnan(PG)));
end


LL = NormalizedReference.Results.LambdaOpt;

LG = DiffusionReference.Results.LambdaOpt;


Matching = (LL == LG) | ...
    (isnan(LL) & isnan(LG));


Equivalence.LambdaMismatches = nnz(~Matching);


assert(NumEquivalentFeaturePairs == ...
    NumK*NumSessions*NumDirections);

assert(NumEquivalentKernelPairs == ...
    NumK*NumSessions*NumDirections);


clear NormalizedReference DiffusionReference;
clear L G UL UG EL EG PL PG;
clear FL FG KL KG LL LG;



%% 7. Test 13 - Checkpoint recovery


%% 7.1. Construct synthetic interrupted execution

% Configuration 1 is complete.
% Configuration 2 has completed its first three cutoffs.
% Configuration 3 has not been started.

ResumeIndices = 1:3;


for gso = 1:2

    Filename = sprintf( ...
        'Paper3_GSO_%s.mat',GSOLabels{gso});


    Source = fullfile(ProductionDir,Filename);

    Destination = fullfile(ResumeDir,Filename);


    copyfile(Source,Destination);
end


PartialFile = fullfile(ResumeDir, ...
    sprintf('Paper3_GSO_%s.mat',GSOLabels{2}));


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

ResumeOpts.GSOIndices = ResumeIndices;



%% 7.2. Resume execution

RunProductionScript(ScriptFile,ResumeOpts);


ResumeTraceFile = fullfile( ...
    ResumeDir,'Layer5_ValidationTrace.mat');


ResumeLoaded = load( ...
    ResumeTraceFile,'ValidationTrace');


ResumeTrace = ResumeLoaded.ValidationTrace;


clear ResumeLoaded;


RecoveredCutoffs = 0;

RecoveredKernels = 0;

RecoveredPredictionValues = 0;


for gso = ResumeIndices

    Filename = sprintf( ...
        'Paper3_GSO_%s.mat',GSOLabels{gso});


    Original = load(fullfile(ProductionDir,Filename));

    Recovered = load(fullfile(ResumeDir,Filename));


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


    if gso == 1

        CompareExact(Recovered.Results.Runtime, ...
            Original.Results.Runtime, ...
            'Completed configuration runtime');


        ExpectedNew = 0;

    elseif gso == 2

        CompareExact(Recovered.Results.Runtime(1:3), ...
            Original.Results.Runtime(1:3), ...
            'Preserved partial runtime');


        ExpectedNew = 2;

    else

        ExpectedNew = NumK;
    end


    T = ResumeTrace.Operators.(GSOLabels{gso});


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



%% 7.3. Verify fully completed rerun

Before = cell(numel(ResumeIndices),1);


for gso = ResumeIndices

    Filename = sprintf( ...
        'Paper3_GSO_%s.mat',GSOLabels{gso});


    Before{gso} = load(fullfile(ResumeDir,Filename));
end


RunProductionScript(ScriptFile,ResumeOpts);


for gso = ResumeIndices

    Filename = sprintf( ...
        'Paper3_GSO_%s.mat',GSOLabels{gso});


    After = load(fullfile(ResumeDir,Filename));


    assert(isequaln(Before{gso},After), ...
        'Completed result archive changed on rerun.');
end


Rerun = load(ResumeTraceFile,'ValidationTrace');


for gso = ResumeIndices

    T = Rerun.ValidationTrace.Operators.( ...
        GSOLabels{gso});


    assert(all(cellfun(@isempty,T.Features)));

    assert(all(cellfun(@isempty,T.Kernels(:))));
end


clear Before After Rerun T;



%% 8. Test 14 - Incompatible checkpoint rejection

ReferenceFilename = sprintf( ...
    'Paper3_GSO_%s.mat',GSOLabels{1});


ReferenceFile = fullfile( ...
    ProductionDir,ReferenceFilename);


InvalidFile = fullfile( ...
    InvalidDir,ReferenceFilename);


Reference = load(ReferenceFile);


InvalidOpts = ExecutionOpts;

InvalidOpts.DataDirSave = InvalidDir;

InvalidOpts.GSOIndices = 1;

InvalidOpts.Resume = true;


InvalidCases = { ...
    'Scrubbing threshold', ...
    'Regularization grid', ...
    'Graph shift operator', ...
    'Diffusion parameter', ...
    'Eigenvalue ordering', ...
    'Prediction dimensions', ...
    'Noncontiguous completion', ...
    'Resume disabled'};


ExpectedMessages = { ...
    'Checkpoint configuration differs', ...
    'Checkpoint prediction settings differ', ...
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

            Bad.Results.GraphShiftOperator = ...
                'adjacency';

        case 4

            Bad.Results.Alpha = 0.5;

        case 5

            Bad.Results.EigenvalueOrder = 'descend';

        case 6

            Bad.Results.R2 = ...
                Bad.Results.R2(1:end-1,:,:,:,:);

        case 7

            Bad.Results.Completed(2) = false;

        case 8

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



%% 9. Global validation counts

ExpectedOperators = S*NumConfigurations;

ExpectedPairedFC = ...
    S*NumConfigurations*NumK*NumSessions;

ExpectedKernels = ...
    NumConfigurations*NumK*NumSessions*NumDirections;

ExpectedPredictionValues = ...
    ExpectedKernels*NumOuterSplits*NumFactors;


assert(Counts.Initialization == NumConfigurations);

assert(Counts.Structural == ExpectedOperators);

assert(Counts.Operators == ExpectedOperators);

assert(Counts.OperatorInfo == ExpectedOperators);

assert(Counts.OperatorDefinitions == ExpectedOperators);

assert(Counts.Harmonics == ExpectedOperators);

assert(Counts.Eigenvalues == ExpectedOperators);

assert(Counts.SpectralDiagnostics == ExpectedOperators);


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


assert(Counts.Metadata == 7*NumConfigurations);

assert(Counts.Archives == NumConfigurations);


assert(RecoveredPredictionValues == ...
    numel(ResumeIndices)*3*prod(ResultDimensions));


assert(NumRejected == numel(InvalidCases));



%% 10. Final validation report


%% 10.1. Test outcomes

fprintf('\n========================================\n');

fprintf('Layer 5 integration validation summary\n');

fprintf('========================================\n');


fprintf('Test 1: Shared initialization - PASSED\n');

fprintf('Test 2: Native structural matrices - PASSED\n');

fprintf('Test 3: Historical graph operators - PASSED\n');

fprintf('Test 4: Independent operator definitions - PASSED\n');

fprintf('Test 5: Harmonics and eigenvalues - PASSED\n');

fprintf('Test 6: Spectral diagnostics - PASSED\n');

fprintf('Test 7: Individual filtered FC - PASSED\n');

fprintf('Test 8: Features and kernels - PASSED\n');

fprintf('Test 9: Behavioral prediction - PASSED\n');

fprintf('Test 10: Terminal cutoff diagnostics - PASSED\n');

fprintf('Test 11: Saved result structure - PASSED\n');

fprintf('Test 12: Normalized/diffusion equivalence - PASSED\n');

fprintf('Test 13: Checkpoint recovery - PASSED\n');

fprintf('Test 14: Invalid checkpoints - PASSED\n');



%% 10.2. Comparison counts

fprintf('\nComparison counts:\n');


Fields = fieldnames(Counts);


for i = 1:numel(Fields)

    Field = Fields{i};


    fprintf('%s: %d\n',Field,Counts.(Field));
end


fprintf('Total scalar prediction comparisons: %d\n', ...
    Counts.R2+Counts.R2_Cova+Counts.LambdaOpt);



%% 10.3. Numerical discrepancies

fprintf('\nMaximum numerical discrepancies:\n');


Fields = fieldnames(MaxErrors);


for i = 1:numel(Fields)

    Field = Fields{i};


    fprintf('%s: %.12g\n',Field,MaxErrors.(Field));
end



%% 10.4. Operator-specific spectral diagnostics

fprintf('\nOperator-specific spectral diagnostics:\n');


disp(struct2table(OperatorSummary));



%% 10.5. Normalized/diffusion equivalence

fprintf('\nNormalized/diffusion alpha=0 equivalence:\n');

fprintf('Operator pairs: %d\n',NumOperatorPairs);

fprintf('Eigenvalue pairs: %d\n',NumEigenvaluePairs);

fprintf('Projector pairs: %d\n',NumProjectorPairs);

fprintf('Spectrally separated projectors: %d\n', ...
    NumSeparatedProjectors);

fprintf('Ambiguous spectral boundaries: %d\n', ...
    NumAmbiguousProjectors);

fprintf('Feature matrix pairs: %d\n', ...
    NumEquivalentFeaturePairs);

fprintf('Kernel pairs: %d\n', ...
    NumEquivalentKernelPairs);


Fields = fieldnames(Equivalence);


for i = 1:numel(Fields)

    Field = Fields{i};


    fprintf('%s: %.12g\n',Field,Equivalence.(Field));
end


fprintf(['Downstream equivalence discrepancies are ' ...
         'reported as diagnostics.\n']);



%% 10.6. Checkpoint validation

fprintf('\nCheckpoint validation:\n');

fprintf('Recovered cutoffs: %d\n',RecoveredCutoffs);

fprintf('Recovered kernels: %d\n',RecoveredKernels);

fprintf('Compared prediction values: %d\n', ...
    RecoveredPredictionValues);

fprintf('Rejected incompatible checkpoints: %d/%d\n', ...
    NumRejected,numel(InvalidCases));



%% 10.7. Runtime and cleanup

fprintf('\nMigrated production runtime: %.2f seconds\n', ...
    sum(ProductionRuntime));

fprintf('Total validation runtime: %.2f seconds\n', ...
    toc(ValidationTimer));


clear CleanupObject;


assert(~isfolder(TemporaryDir));


fprintf('Temporary output files removed.\n');


fprintf('\nAll 14 Layer 5 integration tests passed.\n');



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



function Error = DiagnosticDifference(A,B)
% Report the maximum discrepancy across jointly
% finite entries without requiring numerical equality.

    assert(isequal(size(A),size(B)));


    Valid = isfinite(A) & isfinite(B);


    if any(Valid(:))

        Error = max(abs( ...
            double(A(Valid))-double(B(Valid))));

    else

        Error = NaN;
    end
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