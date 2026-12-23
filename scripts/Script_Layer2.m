% Script_Layer2
%
% Description:
%   Paper 3 - Layer 2: Structural connectivity weighting.
%
%   Investigates the influence of structural connectivity
%   edge weighting on behavioral prediction from low- and
%   high-frequency graph-filtered functional connectivity.
%
%   Individualized connectome harmonics are computed
%   separately for each structural connectivity property
%   using the symmetric normalized graph Laplacian.
%
% Structural properties:
%   1. Number of fibers
%   2. Normalized fiber density
%   3. Median fiber length
%   4. Median fractional anisotropy
%   5. Median apparent diffusion coefficient
%
% Notes:
%   - Historical structural property indices and result
%     labels are retained.
%   - The original adjacency diagonal is retained.
%   - Native numerical precision is preserved during
%     harmonic computation and rectangular filtering.
%   - FC feature matrices are stored in single precision.
%   - Subject similarity kernels are computed using
%     Pearson correlation in double precision.
%   - Archived family-aware prediction partitions are
%     used during production execution.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Invalid subject similarity kernels cause execution
%     to stop.
%   - Results are saved after each completed cutoff.
%   - Compatible incomplete runs can be resumed.
%
% Outputs:
%   Paper3_Property_FiberCount.mat
%   Paper3_Property_NormalizedFiberDensity.mat
%   Paper3_Property_MedianLength.mat
%   Paper3_Property_MedianFA.mat
%   Paper3_Property_MedianADC.mat
%
%   Each file contains Results, PredOpts and Cfg.
%
%   Prediction result dimensions:
%       Cutoff x outer split x behavioral factor x
%       session x filter direction
%
% Dependencies:
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_LoadPredictionSplits
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeFilteredFC
%   GSPTB_ComputeSubjectSimilarityKernel
%   GSPTB_KernelRidgeRegression_MultiTarget



%% 1. User-defined execution settings

% Optional execution settings can be supplied by
% a calling validation script.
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

Root = ExecutionOpts.Root;

DataDirSave = ExecutionOpts.DataDirSave;

ExecutionTimer = tic;

% Create the output directory if necessary.
if ~exist(DataDirSave,'dir')

    mkdir(DataDirSave);
end

if ExecutionOpts.ValidationMode

    ValidationTrace = struct();
end



%% 2. Configuration and data initialization


%% 2.1. Analysis configuration

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

% Reduced-cohort settings are permitted only during
% explicit integration validation.
if ExecutionOpts.ValidationMode

    Cfg.Data.ToLoad = ExecutionOpts.ToLoad;

    Cfg.Prediction.NumOuterSplits = ...
        ExecutionOpts.NumOuterSplits;

    Cfg.Prediction.NumInnerFolds = ...
        ExecutionOpts.NumInnerFolds;

    Cfg.Prediction.Lambda = ExecutionOpts.Lambda;
end

% Load geometry and derive atlas-dependent settings.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

if ExecutionOpts.ValidationMode

    Cfg.Filtering.KValues = ExecutionOpts.KValues;
end

% Load functional, behavioral and family data.
Data = GSPTB_LoadPaper3Data(Cfg,Root);


%% 2.2. Dataset dimensions and spectral cutoffs

S = Data.NumSubjects;

R = Data.NumRegions;

SubjectIndices = Data.SubjectIndices;

KValues = Cfg.Filtering.KValues;

NumK = numel(KValues);

NumSessions = numel(Cfg.Tasks.Names);

NumDirections = 2;

assert(NumSessions == 2, ...
    'Layer 2 requires two resting-state sessions.');

assert(isequal(Cfg.Tasks.Names,{'REST1','REST2'}), ...
    'Unexpected resting-state session configuration.');

assert(all(Cfg.Tasks.NumRuns == 2), ...
    'Layer 2 requires two acquisitions per session.');



%% 3. Behavioral prediction initialization


%% 3.1. Shared prediction settings

PredOpts = struct();

PredOpts.NumOuterSplits = ...
    Cfg.Prediction.NumOuterSplits;

PredOpts.NumInnerFolds = ...
    Cfg.Prediction.NumInnerFolds;

PredOpts.LeftOutFraction = ...
    Cfg.Prediction.LeftOutFraction;

PredOpts.Lambda = Cfg.Prediction.Lambda;

PredOpts.FamilyKernel = Data.FamilyKernel;

% Explicitly retain the historical FD adjustment.
PredOpts.IncludeIntercept = false;


%% 3.2. Session-specific motion covariates

FDAll = Data.FramewiseDisplacement;

% Preserve the historical mean FD computation,
% including frames subsequently removed by scrubbing.
PredOpts.Covariate_REST1 = reshape( ...
    mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

PredOpts.Covariate_REST2 = reshape( ...
    mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);

assert(all(isfinite(PredOpts.Covariate_REST1)), ...
    'REST1 motion covariates contain nonfinite values.');

assert(all(isfinite(PredOpts.Covariate_REST2)), ...
    'REST2 motion covariates contain nonfinite values.');


%% 3.3. Prediction partitions

if ExecutionOpts.ValidationMode

    % Reduced-cohort partitions are generated and
    % independently checked by the validation script.
    PredOpts.Splits = ExecutionOpts.Splits;

    SplitInfo = [];

else

    % Production execution always uses the archived
    % full-cohort prediction partitions.
    [PredOpts.Splits,SplitInfo] = ...
        GSPTB_LoadPredictionSplits(Cfg,Data,Root);
end

NumOuter = PredOpts.NumOuterSplits;


%% 3.4. Behavioral targets

FactorNames = Cfg.Behavior.Names;

NumFactors = numel(FactorNames);

B = zeros(S,NumFactors);

for t = 1:NumFactors

    B(:,t) = double( ...
        Data.FactorScores.(FactorNames{t})(:));
end

assert(all(isfinite(B(:))), ...
    'Behavioral targets contain nonfinite values.');

if ExecutionOpts.ValidationMode

    ValidationTrace.SubjectIndices = SubjectIndices;

    ValidationTrace.RegionIndices = Data.RegionIndices;

    ValidationTrace.B = B;

    ValidationTrace.Covariate_REST1 = ...
        PredOpts.Covariate_REST1;

    ValidationTrace.Covariate_REST2 = ...
        PredOpts.Covariate_REST2;

    ValidationTrace.FamilyKernel = ...
        PredOpts.FamilyKernel;

    ValidationTrace.Splits = PredOpts.Splits;
end



%% 4. Structural property and feature configuration


%% 4.1. Structural connectivity properties

% Retain the historical structural property indices.
PropIndices = Cfg.Structural.PropertyIndices;

assert(isequal(PropIndices,[1,3,5,6,7]), ...
    'Unexpected structural property configuration.');

% Names used in the consolidated input archive.
InputPropertyNames = ...
    Cfg.Structural.PropertyNames(PropIndices);

% Historical result labels and output filenames.
PropNames = { ...
    'FiberCount', ...
    'NormalizedFiberDensity', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};

NumProperties = numel(PropIndices);

assert(numel(InputPropertyNames) == NumProperties);

assert(numel(PropNames) == NumProperties);


%% 4.2. Functional connectivity vectorization

% Retain the upper triangle excluding the diagonal.
Mask = triu(true(R),1);

NumEdges = nnz(Mask);

DirectionLabels = {'low','high'};


%% 4.3. Expected result dimensions

% K x outer split x behavioral factor x session
% x filter direction.
ResultDimensions = [ ...
    NumK,NumOuter,NumFactors,NumSessions,NumDirections];


%% 4.4. Initialization summary

fprintf(['Paper 3 - Layer 2: Structural ' ...
    'connectivity weighting\n']);

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Structural properties: %d\n',NumProperties);

fprintf('Resting-state sessions: %d\n',NumSessions);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Filtering directions: %d\n',NumDirections);

fprintf('FC features: %d\n',NumEdges);

fprintf('Behavioral targets: %d\n',NumFactors);

fprintf('Outer prediction splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',PredOpts.NumInnerFolds);

fprintf('Regularization values: %d\n', ...
    numel(PredOpts.Lambda));



%% 5. Structural property loop

% Retain the historical collection of results
% across structural properties.
Results_Property = struct();

NumKernelsComputed = 0;

NumCutoffsComputed = 0;

if ExecutionOpts.ValidationMode

    ValidationTrace.PropIndices = PropIndices;

    ValidationTrace.InputPropertyNames = ...
        InputPropertyNames;

    ValidationTrace.PropNames = PropNames;

    ValidationTrace.Properties = struct();
end

for p = 1:NumProperties

    PropertyTimer = tic;

    CurrentPropertyIndex = PropIndices(p);

    CurrentPropertyName = PropNames{p};

    CurrentInputName = InputPropertyNames{p};

    fprintf('\nProcessing structural property: %s\n', ...
        CurrentPropertyName);

    fprintf('Structural property %d/%d\n', ...
        p,NumProperties);


    %% 5.1. Output filename and expected metadata

    OutputFile = fullfile(DataDirSave, ...
        sprintf('Paper3_Property_%s.mat', ...
        CurrentPropertyName));

    ExpectedMetadata = struct();

    ExpectedMetadata.PropertyIndex = ...
        CurrentPropertyIndex;

    ExpectedMetadata.PropertyName = ...
        CurrentPropertyName;

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = SubjectIndices;


    %% 5.2. Result initialization and checkpoint recovery

    if isfile(OutputFile)

        assert(ExecutionOpts.Resume, ...
            ['Output file already exists. Select a new ' ...
             'output directory or enable resumption.']);

        Previous = load(OutputFile, ...
            'Results','PredOpts','Cfg');

        % Check that the checkpoint was generated using
        % identical analysis and prediction settings.
        assert(isequaln(Previous.Cfg,Cfg), ...
            'Checkpoint configuration differs.');

        assert(isequaln(Previous.PredOpts,PredOpts), ...
            'Checkpoint prediction settings differ.');

        Results = Previous.Results;

        % Validate historical metadata.
        MetadataFields = fieldnames(ExpectedMetadata);

        for m = 1:numel(MetadataFields)

            Field = MetadataFields{m};

            assert(isfield(Results,Field), ...
                'Missing checkpoint metadata: %s.',Field);

            assert(isequaln(Results.(Field), ...
                ExpectedMetadata.(Field)), ...
                'Checkpoint metadata differs: %s.',Field);
        end

        % Validate prediction result dimensions.
        PredictionFields = {'R2','R2_Cova','LambdaOpt'};

        for m = 1:numel(PredictionFields)

            Field = PredictionFields{m};

            assert(isequal(size(Results.(Field)), ...
                ResultDimensions), ...
                'Unexpected checkpoint dimensions: %s.', ...
                Field);
        end

        % Validate completion and runtime vectors.
        assert(islogical(Results.Completed));

        assert(isequal( ...
            size(Results.Completed),[NumK,1]));

        assert(isequal( ...
            size(Results.Runtime),[NumK,1]));

        assert(all(isfinite( ...
            Results.Runtime(Results.Completed))));

        assert(all( ...
            Results.Runtime(Results.Completed) >= 0));

        % Completed cutoffs must form a contiguous prefix.
        NumCompleted = nnz(Results.Completed);

        ExpectedCompleted = false(NumK,1);

        ExpectedCompleted(1:NumCompleted) = true;

        assert(isequal( ...
            Results.Completed,ExpectedCompleted), ...
            'Checkpoint completion sequence is inconsistent.');

        StartK = find(~Results.Completed,1,'first');

        clear Previous;

        if isempty(StartK)

            fprintf('Structural property already completed.\n');

            Results_Property.(CurrentPropertyName) = ...
                Results;

            % Continue to the next structural property.
            continue;
        end

        fprintf('Resuming at K = %d.\n',KValues(StartK));

    else

        % Initialize a new result structure.
        Results = ExpectedMetadata;

        Results.R2 = nan(ResultDimensions);

        Results.R2_Cova = nan(ResultDimensions);

        Results.LambdaOpt = nan(ResultDimensions);

        Results.Runtime = nan(NumK,1);

        Results.Completed = false(NumK,1);

        StartK = 1;
    end


    %% 5.3. Structural connectivity loading

    % Load the current structural connectivity property
    % without changing its native numerical precision.
    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,CurrentPropertyIndex);

    if ExecutionOpts.ValidationMode

        PropertyTrace = struct();

        PropertyTrace.Adj = Adj;
    end


    %% 5.4. Individualized connectome harmonics

    HarmonicsTimer = tic;

    U = cell(S,1);

    Lambda = cell(S,1);

    if ExecutionOpts.ValidationMode

        PropertyTrace.L = cell(S,1);
    end

    for s = 1:S

        % Preserve the original normalized Laplacian
        % computation and native adjacency precision.
        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        % Preserve the original ascending harmonic order.
        [U{s},Lambda{s}] = ...
            GSPTB_ComputeSortedHarmonics(L);

        if ExecutionOpts.ValidationMode

            PropertyTrace.L{s} = L;
        end

        if mod(s,100) == 0 || s == S

            fprintf('Harmonics: %d/%d participants\n',s,S);
        end
    end

    if ExecutionOpts.ValidationMode

        PropertyTrace.U = U;

        PropertyTrace.Lambda = Lambda;

        PropertyTrace.Features = cell(NumK,1);

        PropertyTrace.Kernels = cell( ...
            NumK,NumSessions,NumDirections);
    end

    % Structural matrices and Laplacians are no longer
    % required for the production computations.
    clear Adj L;

    fprintf('Harmonic computation: %.2f seconds\n', ...
        toc(HarmonicsTimer));


    %% 5.5. Spectral cutoff loop

    for k = StartK:NumK

        K = KValues(k);

        CutoffTimer = tic;

        fprintf('\nProcessing K = %d (%d/%d)\n', ...
            K,k,NumK);


        %% 5.5.1. FC feature allocation

        FC = cell(NumSessions,NumDirections);

        for session = 1:NumSessions

            for direction = 1:NumDirections

                FC{session,direction} = ...
                    zeros(S,NumEdges,'single');
            end
        end


        %% 5.5.2. Filtered FC computation

        for s = 1:S

            % Retain the native precision of the
            % individualized harmonic basis.
            CurrentU = U{s};

            for session = 1:NumSessions

                VariableName = ...
                    ['X_',Cfg.Tasks.Names{session}];

                X = Data.(VariableName){s};

                RunIndices = (session-1)*2+(1:2);

                FD = FDAll(:,s,RunIndices);

                % Preserve the historical rectangular
                % filtering procedure, including native
                % spectral arithmetic and reconstruction
                % using truncated harmonic bases.
                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    CurrentU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);

                assert(all(isfinite(FL(:))) && ...
                    all(isfinite(FH(:))), ...
                    ['Nonfinite FC: property %s, ' ...
                     'participant %d, session %d, K %d.'], ...
                    CurrentPropertyName,s,session,K);

                % Retain the historical feature
                % vectorization and storage precision.
                FC{session,1}(s,:) = single(FL(Mask));

                FC{session,2}(s,:) = single(FH(Mask));
            end

            if mod(s,100) == 0 || s == S

                fprintf('Filtered FC: %d/%d participants\n', ...
                    s,S);
            end
        end

        if ExecutionOpts.ValidationMode

            PropertyTrace.Features{k} = FC;
        end


        %% 5.5.3. Subject similarity kernels and prediction

        for session = 1:NumSessions

            PredOptsSession = PredOpts;

            % Select the corresponding session-specific
            % motion covariate.
            if session == 1

                PredOptsSession.Covariate = ...
                    PredOpts.Covariate_REST1;

            else

                PredOptsSession.Covariate = ...
                    PredOpts.Covariate_REST2;
            end

            for direction = 1:NumDirections

                fprintf('Prediction: %s, %s\n', ...
                    Cfg.Tasks.Names{session}, ...
                    DirectionLabels{direction});

                % Construct the historical Pearson
                % subject similarity kernel.
                [Ker,IsValid,Reason] = ...
                    GSPTB_ComputeSubjectSimilarityKernel( ...
                    FC{session,direction},'pearson');

                % Invalid kernels are not expected for
                % this methodological layer.
                assert(IsValid, ...
                    ['Invalid kernel: property %s, ' ...
                     'session %d, K %d, direction %d. %s'], ...
                    CurrentPropertyName,session,K, ...
                    direction,Reason);

                if ExecutionOpts.ValidationMode

                    PropertyTrace.Kernels{ ...
                        k,session,direction} = Ker;
                end

                % Nested multi-target behavioral prediction.
                Pred = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
                    Ker,B,PredOptsSession);

                % Preserve the historical result indexing.
                Results.R2(k,:,:,session,direction) = ...
                    reshape(Pred.R2, ...
                    1,NumOuter,NumFactors);

                Results.R2_Cova(k,:,:,session,direction) = ...
                    reshape(Pred.R2_Cova, ...
                    1,NumOuter,NumFactors);

                Results.LambdaOpt(k,:,:,session,direction) = ...
                    reshape(Pred.LambdaOpt, ...
                    1,NumOuter,NumFactors);

                NumKernelsComputed = NumKernelsComputed+1;
            end
        end


        %% 5.5.4. Result storage and progress reporting

        Results.Runtime(k) = toc(CutoffTimer);

        Results.Completed(k) = true;

        NumCutoffsComputed = NumCutoffsComputed+1;

        fprintf('K = %d completed in %.2f seconds\n', ...
            K,Results.Runtime(k));

        % Checkpoint after every completed cutoff.
        save(OutputFile,'Results','PredOpts','Cfg','-v7.3');

        % Release feature matrices before allocating
        % those corresponding to the next cutoff.
        clear FC FL FH Ker Pred;
    end


    %% 5.6. Structural property completion

    assert(all(Results.Completed), ...
        'Not all spectral cutoffs were completed.');

    Results_Property.(CurrentPropertyName) = Results;

    if ExecutionOpts.ValidationMode

        ValidationTrace.Properties.(CurrentPropertyName) = ...
            PropertyTrace;

        clear PropertyTrace;
    end

    % Release property-specific harmonic bases.
    clear U Lambda CurrentU;

    fprintf('\nStructural property completed: %s\n', ...
        CurrentPropertyName);

    fprintf('Completed cutoffs: %d/%d\n', ...
        nnz(Results.Completed),NumK);

    fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
        sum(Results.Runtime));

    fprintf('Current property execution: %.2f seconds\n', ...
        toc(PropertyTimer));

    fprintf('Results saved to:\n%s\n',OutputFile);
end



%% 6. Execution summary

ExpectedKernels = NumCutoffsComputed* ...
    NumSessions*NumDirections;

assert(NumKernelsComputed == ExpectedKernels, ...
    'Unexpected number of computed kernels.');

TotalCutoffRuntime = 0;

for p = 1:NumProperties

    CurrentPropertyName = PropNames{p};

    assert(isfield(Results_Property,CurrentPropertyName));

    CurrentResults = ...
        Results_Property.(CurrentPropertyName);

    assert(all(CurrentResults.Completed), ...
        'Incomplete structural property: %s.', ...
        CurrentPropertyName);

    TotalCutoffRuntime = TotalCutoffRuntime+ ...
        sum(CurrentResults.Runtime);
end

fprintf('\nLayer 2 execution summary\n');

fprintf('Completed structural properties: %d/%d\n', ...
    numel(fieldnames(Results_Property)),NumProperties);

fprintf('Cutoffs computed during this execution: %d\n', ...
    NumCutoffsComputed);

fprintf('Kernels computed during this execution: %d\n', ...
    NumKernelsComputed);

fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
    TotalCutoffRuntime);

fprintf('Current execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));



%% 7. Validation trace storage

% Validation intermediates are not included in the
% scientific result archives.
if ExecutionOpts.ValidationMode

    ValidationFile = fullfile( ...
        DataDirSave,'Layer2_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

% Prevent execution settings from persisting into
% a subsequent interactive execution.
clear ExecutionOpts;

fprintf('\nLayer 2 completed successfully.\n');