% Script_Layer5
%
% Description:
%   Paper 3 - Layer 5: Graph operators and diffusion
%   embeddings.
%
%   Investigates the influence of graph operator
%   selection on the predictive utility of filtered
%   functional connectivity.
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
%   - Lausanne 2018 scale 3, cortex only.
%   - Normalized fiber density.
%   - Native structural precision is retained.
%   - Harmonic ordering depends on the graph operator.
%   - Diffusion harmonics are orthonormal eigenvectors
%     of the symmetric diffusion operator.
%   - No diffusion-time weighting is applied.
%   - Historical rectangular filtering is retained.
%   - FC features are stored in single precision.
%   - Subject similarity kernels are computed in
%     double precision using Pearson correlation.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Shared archived prediction partitions are used.
%   - Results are saved after each completed cutoff.
%   - Compatible incomplete runs can be resumed.
%
% Outputs:
%   Paper3_GSO_Laplacian.mat
%   Paper3_GSO_Normalized.mat
%   Paper3_GSO_Adjacency.mat
%   Paper3_GSO_Modularity.mat
%   Paper3_GSO_Diffusion_0.mat
%   Paper3_GSO_Diffusion_05.mat
%   Paper3_GSO_Diffusion_1.mat
%
%   Each file contains Results, PredOpts and Cfg.
%
%   Prediction result dimensions:
%       Spectral cutoff x outer split x behavioral
%       factor x session x filter direction
%
% Dependencies:
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_LoadPredictionSplits
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeFilteredFC
%   GSPTB_ComputeSubjectSimilarityKernel
%   GSPTB_KernelRidgeRegression_MultiTarget



%% 1. User-defined execution settings

if ~exist('ExecutionOpts','var')

    clear;
    clc;

    ExecutionOpts = struct();
end

if ~isfield(ExecutionOpts,'Root')

    ExecutionOpts.Root = '/path/to/Inputs';
end

if ~isfield(ExecutionOpts,'DataDirSave')

    ExecutionOpts.DataDirSave = '/path/to/Results';
end

if ~isfield(ExecutionOpts,'ValidationMode')

    ExecutionOpts.ValidationMode = false;
end

if ~isfield(ExecutionOpts,'Resume')

    ExecutionOpts.Resume = ~ExecutionOpts.ValidationMode;
end

% Graph operator configurations to execute.
if ~isfield(ExecutionOpts,'GSOIndices')

    ExecutionOpts.GSOIndices = 1:7;
end

Root = ExecutionOpts.Root;

DataDirSave = ExecutionOpts.DataDirSave;

ExecutionTimer = tic;

if ~isfolder(DataDirSave)

    mkdir(DataDirSave);
end



%% 2. Analysis configuration and data loading


%% 2.1. Shared configuration

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

if ExecutionOpts.ValidationMode

    Cfg.Data.ToLoad = ExecutionOpts.ToLoad;

    Cfg.Prediction.NumOuterSplits = ...
        ExecutionOpts.NumOuterSplits;

    Cfg.Prediction.NumInnerFolds = ...
        ExecutionOpts.NumInnerFolds;

    Cfg.Prediction.Lambda = ExecutionOpts.Lambda;
end


%% 2.2. Geometry

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

R = Cfg.Atlas.NumRegions;

assert(R == 216);

assert(isequal(Cfg.Atlas.RegionIndices(:), ...
    [1:108,136:243]'));


%% 2.3. Spectral cutoffs

KValues = Cfg.Filtering.KValues;

assert(isequal(KValues,[5:2:215,216]), ...
    'Unexpected historical spectral sampling.');

if ExecutionOpts.ValidationMode

    KValues = ExecutionOpts.KValues;
end

validateattributes(KValues,{'numeric'}, ...
    {'vector','real','finite','integer', ...
     'nonempty','>=',1,'<=',R});

KValues = KValues(:)';

assert(all(diff(KValues) > 0));

Cfg.Filtering.KValues = KValues;

NumK = numel(KValues);


%% 2.4. Functional and behavioral data

Data = GSPTB_LoadPaper3Data(Cfg,Root);

S = Data.NumSubjects;

SubjectIndices = Data.SubjectIndices;

FDAll = Data.FramewiseDisplacement;

assert(Data.NumRegions == R);

FactorNames = Cfg.Behavior.Names;

NumFactors = numel(FactorNames);

B = zeros(S,NumFactors);

for t = 1:NumFactors

    B(:,t) = double( ...
        Data.FactorScores.(FactorNames{t})(:));
end

assert(all(isfinite(B(:))));


%% 2.5. Feature configuration

NumSessions = numel(Cfg.Tasks.Names);

NumDirections = 2;

assert(isequal( ...
    Cfg.Tasks.Names,{'REST1','REST2'}));

assert(all(Cfg.Tasks.NumRuns == 2));

assert(NumSessions == 2);

DirectionLabels = {'low','high'};

Mask = triu(true(R),1);

NumEdges = nnz(Mask);



%% 3. Behavioral prediction settings

PredOpts = struct();

PredOpts.NumOuterSplits = ...
    Cfg.Prediction.NumOuterSplits;

PredOpts.NumInnerFolds = ...
    Cfg.Prediction.NumInnerFolds;

PredOpts.LeftOutFraction = ...
    Cfg.Prediction.LeftOutFraction;

PredOpts.Lambda = Cfg.Prediction.Lambda;

PredOpts.FamilyKernel = Data.FamilyKernel;

% Preserve historical covariate adjustment.
PredOpts.IncludeIntercept = false;

PredOpts.Covariate_REST1 = reshape( ...
    mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

PredOpts.Covariate_REST2 = reshape( ...
    mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);

assert(all(isfinite(PredOpts.Covariate_REST1)));

assert(all(isfinite(PredOpts.Covariate_REST2)));

if ExecutionOpts.ValidationMode

    PredOpts.Splits = ExecutionOpts.Splits;

else

    [PredOpts.Splits,SplitInfo] = ...
        GSPTB_LoadPredictionSplits(Cfg,Data,Root);
end

NumOuter = PredOpts.NumOuterSplits;

ResultDimensions = [ ...
    NumK,NumOuter,NumFactors, ...
    NumSessions,NumDirections];



%% 4. Graph operator configurations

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

GSOIndices = ExecutionOpts.GSOIndices;

validateattributes(GSOIndices,{'numeric'}, ...
    {'vector','real','finite','integer', ...
     'nonempty','>=',1,'<=',numel(GSONames)});

GSOIndices = GSOIndices(:)';

assert(numel(unique(GSOIndices)) == ...
    numel(GSOIndices));

NumConfigurations = numel(GSOIndices);



%% 5. Structural connectivity


%% 5.1. Structural property selection

PropertyIndex = ...
    Cfg.Structural.ReferencePropertyIndex;

assert(PropertyIndex == 3);

assert(strcmp( ...
    Cfg.Structural.PropertyNames{PropertyIndex}, ...
    'NormalizedFiberDensity'));


%% 5.2. Structural connectivity loading

% Preserve the native numerical precision of the
% historical structural connectivity matrices.
Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,PropertyIndex);


%% 5.3. Validation trace initialization

if ExecutionOpts.ValidationMode

    ValidationTrace = struct();

    ValidationTrace.SubjectIndices = SubjectIndices;

    ValidationTrace.RegionIndices = Data.RegionIndices;

    ValidationTrace.B = B;

    ValidationTrace.FamilyKernel = ...
        PredOpts.FamilyKernel;

    ValidationTrace.Covariate_REST1 = ...
        PredOpts.Covariate_REST1;

    ValidationTrace.Covariate_REST2 = ...
        PredOpts.Covariate_REST2;

    ValidationTrace.Splits = PredOpts.Splits;

    ValidationTrace.KValues = KValues;

    ValidationTrace.PropertyIndex = PropertyIndex;

    ValidationTrace.Adj = Adj;

    ValidationTrace.GSONames = GSONames;

    ValidationTrace.AlphaLevels = AlphaLevels;

    ValidationTrace.GSOLabels = GSOLabels;

    ValidationTrace.GSOOrders = GSOOrders;

    ValidationTrace.GSOIndices = GSOIndices;

    ValidationTrace.Operators = struct();
end



%% 6. Execution summary

fprintf('\nPaper 3 - Layer 5: Graph operators\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('FC features: %d\n',NumEdges);

fprintf('Structural precision: %s\n', ...
    class(Adj{1}));

fprintf('Graph operator configurations: %d\n', ...
    NumConfigurations);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Outer splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n', ...
    PredOpts.NumInnerFolds);

fprintf('Regularization values: %d\n', ...
    numel(PredOpts.Lambda));

fprintf('Total cutoff/configuration combinations: %d\n', ...
    NumConfigurations*NumK);

NumCutoffsComputed = 0;

NumKernelsComputed = 0;

TotalCutoffRuntime = 0;



%% 7. Graph operator comparison

for gso = GSOIndices

    ConfigurationTimer = tic;

    CurrentMethod = GSONames{gso};

    CurrentAlpha = AlphaLevels(gso);

    CurrentLabel = GSOLabels{gso};

    CurrentOrder = GSOOrders{gso};

    fprintf('\n========================================\n');

    fprintf('Graph operator: %s\n',CurrentLabel);

    fprintf('Eigenvalue ordering: %s\n',CurrentOrder);

    fprintf('========================================\n');

    OutputFile = fullfile(DataDirSave, ...
        sprintf('Paper3_GSO_%s.mat',CurrentLabel));


    %% 7.1. Expected historical metadata

    ExpectedMetadata = struct();

    ExpectedMetadata.PropertyIndex = PropertyIndex;

    ExpectedMetadata.GraphShiftOperator = ...
        CurrentMethod;

    ExpectedMetadata.Alpha = CurrentAlpha;

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = SubjectIndices;

    % Additional explicit ordering metadata.
    ExpectedMetadata.EigenvalueOrder = CurrentOrder;


    %% 7.2. Result initialization and checkpoint recovery

    if isfile(OutputFile)

        assert(ExecutionOpts.Resume, ...
            ['Output file already exists. Select a new ' ...
             'output directory or enable resumption.']);

        Previous = load(OutputFile, ...
            'Results','PredOpts','Cfg');

        assert(isequaln(Previous.Cfg,Cfg), ...
            'Checkpoint configuration differs.');

        assert(isequaln(Previous.PredOpts,PredOpts), ...
            'Checkpoint prediction settings differ.');

        Results = Previous.Results;

        MetadataFields = fieldnames(ExpectedMetadata);

        for m = 1:numel(MetadataFields)

            Field = MetadataFields{m};

            assert(isfield(Results,Field), ...
                'Missing checkpoint metadata: %s.',Field);

            assert(isequaln( ...
                Results.(Field),ExpectedMetadata.(Field)), ...
                'Checkpoint metadata differs: %s.',Field);
        end

        PredictionFields = {'R2','R2_Cova','LambdaOpt'};

        for m = 1:numel(PredictionFields)

            Field = PredictionFields{m};

            assert(isequal( ...
                size(Results.(Field)),ResultDimensions), ...
                'Unexpected checkpoint dimensions: %s.', ...
                Field);
        end

        assert(islogical(Results.Completed));

        assert(isequal( ...
            size(Results.Completed),[NumK,1]));

        assert(isequal( ...
            size(Results.Runtime),[NumK,1]));

        assert(all(isfinite( ...
            Results.Runtime(Results.Completed))));

        assert(all( ...
            Results.Runtime(Results.Completed) >= 0));

        NumCompleted = nnz(Results.Completed);

        ExpectedCompleted = false(NumK,1);

        ExpectedCompleted(1:NumCompleted) = true;

        assert(isequal( ...
            Results.Completed,ExpectedCompleted), ...
            'Checkpoint completion sequence is inconsistent.');

        StartK = find( ...
            ~Results.Completed,1,'first');

        clear Previous;

        fprintf('Recovered cutoffs: %d/%d\n', ...
            NumCompleted,NumK);

    else

        Results = ExpectedMetadata;

        Results.R2 = nan(ResultDimensions);

        Results.R2_Cova = nan(ResultDimensions);

        Results.LambdaOpt = nan(ResultDimensions);

        Results.Runtime = nan(NumK,1);

        Results.Completed = false(NumK,1);

        StartK = 1;
    end


    %% 7.3. Configuration-specific validation trace

    if ExecutionOpts.ValidationMode

        OperatorTrace = struct();

        OperatorTrace.Method = CurrentMethod;

        OperatorTrace.Alpha = CurrentAlpha;

        OperatorTrace.Order = CurrentOrder;

        OperatorTrace.G = cell(S,1);

        OperatorTrace.Info = cell(S,1);

        OperatorTrace.U = cell(S,1);

        OperatorTrace.Lambda = cell(S,1);

        OperatorTrace.Features = cell(NumK,1);

        OperatorTrace.Kernels = cell( ...
            NumK,NumSessions,NumDirections);
    end


    %% 7.4. Completed configuration check

    if isempty(StartK)

        fprintf('Configuration already completed.\n');

        TotalCutoffRuntime = ...
            TotalCutoffRuntime+sum(Results.Runtime);

        if ExecutionOpts.ValidationMode

            ValidationTrace.Operators.(CurrentLabel) = ...
                OperatorTrace;

            clear OperatorTrace;
        end

        continue;
    end


    %% 7.5. Individualized graph operators and harmonics

    HarmonicsTimer = tic;

    U = cell(S,1);

    for s = 1:S

        % Retain native structural precision.
        A = Adj{s};

        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,CurrentMethod,CurrentAlpha);

        assert(strcmp(Info.Order,CurrentOrder));

        [U{s},Lambda] = ...
            GSPTB_ComputeSortedHarmonics( ...
            G,Info.Order);

        assert(isequal(size(U{s}),[R,R]));

        assert(isreal(U{s}), ...
            'Complex harmonics detected.');

        assert(all(isfinite(U{s}(:))), ...
            'Nonfinite harmonics detected.');

        assert(isreal(Lambda));

        assert(all(isfinite(Lambda(:))));

        if ExecutionOpts.ValidationMode

            OperatorTrace.G{s} = G;

            OperatorTrace.Info{s} = Info;

            OperatorTrace.U{s} = U{s};

            OperatorTrace.Lambda{s} = Lambda;
        end

        if mod(s,100) == 0 || s == S

            fprintf('Individual harmonics: %d/%d\n', ...
                s,S);
        end
    end

    fprintf('Harmonic computation: %.2f seconds\n', ...
        toc(HarmonicsTimer));

    clear A G Info Lambda;


    %% 7.6. Spectral cutoff loop

    for k = StartK:NumK

        K = KValues(k);

        CutoffTimer = tic;

        fprintf('\nProcessing K = %d (%d/%d)\n', ...
            K,k,NumK);


        %% 7.6.1. FC feature allocation

        FC = cell(NumSessions,NumDirections);

        for session = 1:NumSessions

            for direction = 1:NumDirections

                FC{session,direction} = ...
                    zeros(S,NumEdges,'single');
            end
        end


        %% 7.6.2. Filtered FC computation

        for s = 1:S

            CurrentU = U{s};

            for session = 1:NumSessions

                VariableName = ...
                    ['X_',Cfg.Tasks.Names{session}];

                X = Data.(VariableName){s};

                FD = FDAll(:,s, ...
                    (session-1)*2+(1:2));

                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    CurrentU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);

                assert(all(isfinite(FL(:))) && ...
                    all(isfinite(FH(:))), ...
                    ['Nonfinite FC: subject=%d, ' ...
                     'session=%d, K=%d.'], ...
                    s,session,K);

                FC{session,1}(s,:) = ...
                    single(FL(Mask));

                FC{session,2}(s,:) = ...
                    single(FH(Mask));
            end
        end

        if ExecutionOpts.ValidationMode

            OperatorTrace.Features{k} = FC;
        end


        %% 7.6.3. Subject kernels and prediction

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

                [Ker,IsValid,Reason] = ...
                    GSPTB_ComputeSubjectSimilarityKernel( ...
                    FC{session,direction},'pearson');

                assert(IsValid, ...
                    ['Invalid kernel: K=%d, ' ...
                     'session=%d, direction=%d. %s'], ...
                    K,session,direction,Reason);

                if ExecutionOpts.ValidationMode

                    OperatorTrace.Kernels{ ...
                        k,session,direction} = Ker;
                end

                Pred = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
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

                NumKernelsComputed = ...
                    NumKernelsComputed+1;
            end
        end


        %% 7.6.4. Result storage

        Results.Runtime(k) = toc(CutoffTimer);

        Results.Completed(k) = true;

        NumCutoffsComputed = NumCutoffsComputed+1;

        fprintf('K = %d completed in %.2f seconds\n', ...
            K,Results.Runtime(k));

        save(OutputFile, ...
            'Results','PredOpts','Cfg','-v7.3');

        clear FC FL FH Ker Pred;
        clear CurrentU X FD;
    end


    %% 7.7. Configuration completion

    assert(all(Results.Completed));

    if ExecutionOpts.ValidationMode

        ValidationTrace.Operators.(CurrentLabel) = ...
            OperatorTrace;

        clear OperatorTrace;
    end

    CurrentRuntime = sum(Results.Runtime);

    TotalCutoffRuntime = ...
        TotalCutoffRuntime+CurrentRuntime;

    fprintf('\nConfiguration completed: %s\n', ...
        CurrentLabel);

    fprintf('Completed cutoffs: %d/%d\n', ...
        nnz(Results.Completed),NumK);

    fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
        CurrentRuntime);

    fprintf('Current execution time: %.2f seconds\n', ...
        toc(ConfigurationTimer));

    fprintf('Results saved to:\n%s\n',OutputFile);

    clear U;
end



%% 8. Global execution summary

ExpectedKernels = NumCutoffsComputed* ...
    NumSessions*NumDirections;

assert(NumKernelsComputed == ExpectedKernels);

fprintf('\nLayer 5 execution summary\n');

fprintf('Completed graph operator configurations: %d/%d\n', ...
    NumConfigurations,NumConfigurations);

fprintf('Cutoff/configuration combinations computed: %d\n', ...
    NumCutoffsComputed);

fprintf('Kernels computed during this execution: %d\n', ...
    NumKernelsComputed);

fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
    TotalCutoffRuntime);

fprintf('Current execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));



%% 9. Validation trace storage

if ExecutionOpts.ValidationMode

    ValidationFile = fullfile( ...
        DataDirSave,'Layer5_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

clear ExecutionOpts;

fprintf('\nLayer 5 completed successfully.\n');