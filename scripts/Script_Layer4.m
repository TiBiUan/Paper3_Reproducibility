% Script_Layer4
%
% Description:
%   Paper 3 - Layer 4: Affinity graph construction.
%
%   Investigates the influence of regional structural
%   connectivity profile similarity and subsequent
%   graph sparsification on the predictive utility
%   of filtered functional connectivity.
%
%   Three affinity kernels are examined:
%
%       1. Gaussian
%       2. Cosine
%       3. Spearman
%
%   Two sparsification methods are examined for
%   each affinity kernel:
%
%       1. k-nearest neighbors (kNN)
%       2. Minimum spanning tree (MST)
%
%   Four target graph densities are examined:
%
%       0.1, 0.2, 0.3 and 0.4
%
%   All affinity graphs are subjected to normalized
%   Laplacian eigendecomposition.
%
% Notes:
%   - Lausanne 2018 scale 3, cortex only.
%   - Normalized fiber density.
%   - Affinity computation uses regional structural
%     connectivity profiles.
%   - Gaussian bandwidth multiplier is set to 1.
%   - Negative Spearman correlations are truncated
%     to zero.
%   - Sparsification retains positive affinity weights.
%   - Target and achieved graph densities may differ.
%   - Disconnected graphs are not automatically excluded.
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
%   Paper3_Aff_<kernel>_<method>_<density>.mat
%
%   Density is expressed as an integer percentage
%   in the output filename.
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
%   GSPTB_ComputeAffinityMatrix
%   GSPTB_SparsifyAffinityMatrix
%   GSPTB_ComputeNormalizedLaplacian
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

% Affinity graph configurations to execute.
if ~isfield(ExecutionOpts,'AffinityIndices')

    ExecutionOpts.AffinityIndices = 1:24;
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



%% 4. Affinity graph configurations


%% 4.1. Affinity kernels and sparsification methods

KerNames = {'gaussian','cosine','spearman'};

SparsTypes = { ...
    {'knn','mst'}, ...
    {'knn','mst'}, ...
    {'knn','mst'}};

SparsityLevels = [0.1,0.2,0.3,0.4];

GaussianParameter = 1;


%% 4.2. Configuration enumeration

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

        for st = 1:numel(SparsTypes{ker})

            c = c+1;

            CurrentKernel = KerNames{ker};

            CurrentSparsification = SparsTypes{ker}{st};

            CurrentDensity = SparsityLevels(sl);

            if strcmp(CurrentKernel,'gaussian')

                CurrentParameter = GaussianParameter;

            else

                CurrentParameter = [];
            end

            CurrentLabel = sprintf('%s_%s_%02d', ...
                CurrentKernel, ...
                CurrentSparsification, ...
                round(100*CurrentDensity));

            Configurations(c).Kernel = CurrentKernel;

            Configurations(c).Sparsification = ...
                CurrentSparsification;

            Configurations(c).TargetDensity = ...
                CurrentDensity;

            Configurations(c).Parameter = ...
                CurrentParameter;

            Configurations(c).Label = CurrentLabel;

            Configurations(c).OutputFilename = ...
                sprintf('Paper3_Aff_%s.mat',CurrentLabel);
        end
    end
end

assert(numel(Configurations) == 24);

assert(numel(unique({Configurations.Label})) == 24);


%% 4.3. Selected configurations

AffinityIndices = ExecutionOpts.AffinityIndices;

validateattributes(AffinityIndices,{'numeric'}, ...
    {'vector','real','finite','integer', ...
     'nonempty','>=',1,'<=',numel(Configurations)});

AffinityIndices = AffinityIndices(:)';

assert(numel(unique(AffinityIndices)) == ...
    numel(AffinityIndices));

NumConfigurations = numel(AffinityIndices);



%% 5. Structural connectivity


%% 5.1. Structural property selection

PropertyIndex = ...
    Cfg.Structural.ReferencePropertyIndex;

assert(PropertyIndex == 3);

assert(strcmp( ...
    Cfg.Structural.PropertyNames{PropertyIndex}, ...
    'NormalizedFiberDensity'));


%% 5.2. Structural connectivity loading

% Preserve native structural precision until the
% affinity computation function is invoked.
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

    ValidationTrace.Configurations = Configurations;

    ValidationTrace.AffinityIndices = AffinityIndices;

    ValidationTrace.AffinityGraphs = struct();
end



%% 6. Execution summary

fprintf('\nPaper 3 - Layer 4: Affinity graphs\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('FC features: %d\n',NumEdges);

fprintf('Structural precision: %s\n', ...
    class(Adj{1}));

fprintf('Affinity configurations: %d\n', ...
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



%% 7. Affinity graph comparison

for c = AffinityIndices

    ConfigurationTimer = tic;

    Current = Configurations(c);

    CurrentKernel = Current.Kernel;

    CurrentSparsification = Current.Sparsification;

    CurrentDensity = Current.TargetDensity;

    CurrentParameter = Current.Parameter;

    CurrentLabel = Current.Label;

    fprintf('\n========================================\n');

    fprintf('Affinity configuration: %s\n',CurrentLabel);

    fprintf('Kernel: %s\n',CurrentKernel);

    fprintf('Sparsification: %s\n', ...
        CurrentSparsification);

    fprintf('Target density: %.2f\n',CurrentDensity);

    fprintf('========================================\n');

    OutputFile = fullfile( ...
        DataDirSave,Current.OutputFilename);


    %% 7.1. Expected result metadata

    ExpectedMetadata = struct();

    ExpectedMetadata.PropertyIndex = PropertyIndex;

    ExpectedMetadata.AffinityKernel = CurrentKernel;

    ExpectedMetadata.Sparsification = ...
        CurrentSparsification;

    ExpectedMetadata.TargetDensity = CurrentDensity;

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = SubjectIndices;

    % Additional explicit affinity parameter metadata.
    ExpectedMetadata.AffinityParameter = ...
        CurrentParameter;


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

        AffinityTrace = struct();

        AffinityTrace.Configuration = Current;

        AffinityTrace.Aff = cell(S,1);

        AffinityTrace.AffinityInfo = cell(S,1);

        AffinityTrace.Adj = cell(S,1);

        AffinityTrace.SparsificationInfo = cell(S,1);

        AffinityTrace.L = cell(S,1);

        AffinityTrace.U = cell(S,1);

        AffinityTrace.Lambda = cell(S,1);

        AffinityTrace.Features = cell(NumK,1);

        AffinityTrace.Kernels = cell( ...
            NumK,NumSessions,NumDirections);
    end


    %% 7.4. Completed configuration check

    if isempty(StartK)

        fprintf('Configuration already completed.\n');

        TotalCutoffRuntime = ...
            TotalCutoffRuntime+sum(Results.Runtime);

        if ExecutionOpts.ValidationMode

            ValidationTrace.AffinityGraphs.(CurrentLabel) = ...
                AffinityTrace;

            clear AffinityTrace;
        end

        continue;
    end


    %% 7.5. Affinity graph and harmonic computation

    HarmonicsTimer = tic;

    U = cell(S,1);

    AchievedDensity = nan(S,1);

    NumComponents = nan(S,1);

    NumIsolated = nan(S,1);

    MinDegree = nan(S,1);

    MaxDegree = nan(S,1);

    for s = 1:S

        A = Adj{s};

        % Compute regional SC profile affinities.
        [Aff,AffinityInfo] = ...
            GSPTB_ComputeAffinityMatrix( ...
            A,CurrentKernel,CurrentParameter);

        % Construct the sparsified affinity graph.
        [AdjAff,SparsificationInfo] = ...
            GSPTB_SparsifyAffinityMatrix( ...
            Aff,CurrentDensity,CurrentSparsification);

        % Preserve the historical graph operator.
        L = GSPTB_ComputeNormalizedLaplacian(AdjAff);

        [U{s},Lambda] = ...
            GSPTB_ComputeSortedHarmonics(L);

        assert(isequal(size(U{s}),[R,R]));

        assert(isreal(U{s}), ...
            'Complex harmonics detected.');

        assert(all(isfinite(U{s}(:))), ...
            'Nonfinite harmonics detected.');

        assert(isreal(Lambda));

        assert(all(isfinite(Lambda(:))));

        % Retain graph diagnostics without excluding
        % disconnected affinity graphs.
        AchievedDensity(s) = ...
            SparsificationInfo.AchievedDensity;

        NumComponents(s) = ...
            SparsificationInfo.NumComponents;

        NumIsolated(s) = ...
            SparsificationInfo.NumIsolated;

        MinDegree(s) = ...
            SparsificationInfo.MinDegree;

        MaxDegree(s) = ...
            SparsificationInfo.MaxDegree;

        if ExecutionOpts.ValidationMode

            AffinityTrace.Aff{s} = Aff;

            AffinityTrace.AffinityInfo{s} = AffinityInfo;

            AffinityTrace.Adj{s} = AdjAff;

            AffinityTrace.SparsificationInfo{s} = ...
                SparsificationInfo;

            AffinityTrace.L{s} = L;

            AffinityTrace.U{s} = U{s};

            AffinityTrace.Lambda{s} = Lambda;
        end

        if mod(s,100) == 0 || s == S

            fprintf('Individual harmonics: %d/%d\n', ...
                s,S);
        end
    end

    fprintf('Harmonic computation: %.2f seconds\n', ...
        toc(HarmonicsTimer));

    clear A Aff AdjAff L Lambda;
    clear AffinityInfo SparsificationInfo;


    %% 7.6. Graph diagnostics

    fprintf('\nAffinity graph diagnostics:\n');

    fprintf('Target density: %.4f\n',CurrentDensity);

    fprintf('Mean achieved density: %.6f\n', ...
        mean(AchievedDensity));

    fprintf('Achieved density range: [%.6f, %.6f]\n', ...
        min(AchievedDensity),max(AchievedDensity));

    fprintf('Disconnected graphs: %d/%d\n', ...
        nnz(NumComponents > 1),S);

    fprintf('Graphs with isolated nodes: %d/%d\n', ...
        nnz(NumIsolated > 0),S);

    fprintf('Maximum number of components: %d\n', ...
        max(NumComponents));

    fprintf('Degree range: [%d, %d]\n', ...
        min(MinDegree),max(MaxDegree));

    if ExecutionOpts.ValidationMode

        AffinityTrace.AchievedDensity = AchievedDensity;

        AffinityTrace.NumComponents = NumComponents;

        AffinityTrace.NumIsolated = NumIsolated;

        AffinityTrace.MinDegree = MinDegree;

        AffinityTrace.MaxDegree = MaxDegree;
    end


    %% 7.7. Spectral cutoff loop

    for k = StartK:NumK

        K = KValues(k);

        CutoffTimer = tic;

        fprintf('\nProcessing K = %d (%d/%d)\n', ...
            K,k,NumK);


        %% 7.7.1. FC feature allocation

        FC = cell(NumSessions,NumDirections);

        for session = 1:NumSessions

            for direction = 1:NumDirections

                FC{session,direction} = ...
                    zeros(S,NumEdges,'single');
            end
        end


        %% 7.7.2. Filtered FC computation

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

            AffinityTrace.Features{k} = FC;
        end


        %% 7.7.3. Subject kernels and prediction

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

                    AffinityTrace.Kernels{ ...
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



        %% 7.7.4. Result storage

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


    %% 7.8. Configuration completion

    assert(all(Results.Completed));

    if ExecutionOpts.ValidationMode

        ValidationTrace.AffinityGraphs.(CurrentLabel) = ...
            AffinityTrace;

        clear AffinityTrace;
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

    clear U AchievedDensity NumComponents;
    clear NumIsolated MinDegree MaxDegree;
end



%% 8. Global execution summary

ExpectedKernels = NumCutoffsComputed* ...
    NumSessions*NumDirections;

assert(NumKernelsComputed == ExpectedKernels);

fprintf('\nLayer 4 execution summary\n');

fprintf('Completed affinity configurations: %d/%d\n', ...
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
        DataDirSave,'Layer4_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

clear ExecutionOpts;

fprintf('\nLayer 4 completed successfully.\n');