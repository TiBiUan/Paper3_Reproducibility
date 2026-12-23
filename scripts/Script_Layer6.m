% Script_Layer6
%
% Description:
%   Paper 3 - Layer 6: Spectral filter shape and
%   bandwidth matching.
%
%   Investigates how smooth spectral filtering and
%   alternative bandwidth matching criteria affect
%   behavioral prediction from graph-filtered
%   functional connectivity.
%
%   Individualized connectome harmonics are computed
%   from normalized fiber density structural
%   connectivity matrices.
%
%   Heat and regularized spectral filters are
%   calibrated to match either the effective harmonic
%   count or the retained spectral power associated
%   with reference rectangular filters.
%
% Filter configurations:
%   1. Heat_Indices
%   2. Heat_Power
%   3. Regularized_Indices
%   4. Regularized_Power
%
% Notes:
%   - Corresponds to the historical Layer 6A analysis.
%   - Exploratory Layer 6B/C analyses are excluded.
%   - The original adjacency diagonal is retained.
%   - Eigenvalues are computed using the historical
%     Rayleigh quotient convention.
%   - Fourier coefficients and spectral power are
%     cached in single precision.
%   - Spectral power is computed before Fourier
%     coefficient quantization.
%   - Filtered signal reconstruction and kernel
%     computation use double precision.
%   - Archived family-aware prediction partitions
%     are used during production execution.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Invalid subject similarity kernels cause
%     execution to stop.
%   - Results are saved after each completed cutoff.
%   - Compatible incomplete runs can be resumed.
%
% Outputs:
%   Paper3_Filter_Layer6A.mat
%
%   Contains Results, PredOpts and Cfg.
%
%   Prediction result dimensions:
%       Cutoff x outer split x behavioral factor x
%       session x filter direction x filter
%
%   Calibration summary dimensions:
%       Cutoff x session x filter direction x filter
%
% Dependencies:
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_LoadPredictionSplits
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ComputeSpectralFilter
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_ComputeRegionalFeatures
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

% Retain the historical output filename for
% compatibility with downstream analysis scripts.
OutputFile = fullfile( ...
    DataDirSave,'Paper3_Filter_Layer6A.mat');

% Validation intermediates are stored separately
% from the production result archive.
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

NumSessions = numel(Cfg.Tasks.Names);

KValues = Cfg.Filtering.KValues;

NumK = numel(KValues);

SubjectIndices = Data.SubjectIndices;

assert(NumSessions == 2, ...
    'Layer 6 requires two resting-state sessions.');

assert(isequal(Cfg.Tasks.Names,{'REST1','REST2'}), ...
    'Unexpected resting-state session configuration.');

assert(all(Cfg.Tasks.NumRuns == 2), ...
    'Layer 6 requires two acquisitions per session.');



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



%% 4. Spectral filtering configuration


%% 4.1. Filter families and matching criteria

FilterMethods = { ...
    'heat','heat','regularized','regularized'};

FilterCriteria = { ...
    'indices','power','indices','power'};

FilterLabels = { ...
    'Heat_Indices', ...
    'Heat_Power', ...
    'Regularized_Indices', ...
    'Regularized_Power'};

NumFilters = numel(FilterLabels);

DirectionLabels = {'low','high'};

NumDirections = numel(DirectionLabels);


%% 4.2. Functional connectivity vectorization

% Retain the upper triangle excluding the diagonal.
Mask = triu(true(R),1);

NumEdges = nnz(Mask);


%% 4.3. Initialization summary

fprintf(['Paper 3 - Layer 6: Spectral filter ' ...
    'shape and bandwidth matching\n']);

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Resting-state sessions: %d\n',NumSessions);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Filter configurations: %d\n',NumFilters);

fprintf('Filtering directions: %d\n',NumDirections);

fprintf('FC features: %d\n',NumEdges);

fprintf('Behavioral targets: %d\n',NumFactors);

fprintf('Outer prediction splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',PredOpts.NumInnerFolds);

fprintf('Regularization values: %d\n', ...
    numel(PredOpts.Lambda));



%% 5. Result initialization and checkpoint recovery


%% 5.1. Expected result dimensions

% Prediction result dimensions:
% K x outer split x factor x session x direction
% x filter configuration.
ResultDimensions = [ ...
    NumK,NumOuter,NumFactors,NumSessions, ...
    NumDirections,NumFilters];

% Calibration summary dimensions:
% K x session x direction x filter configuration.
CalibrationDimensions = [ ...
    NumK,NumSessions,NumDirections,NumFilters];


%% 5.2. Expected result metadata

% Retain the historical metadata for compatibility
% with downstream analysis and visualization scripts.
ExpectedMetadata = struct();

ExpectedMetadata.Layer = '6A';

ExpectedMetadata.Description = ...
    'Spectral filter shape and bandwidth matching';

ExpectedMetadata.KValues = KValues;

ExpectedMetadata.FactorNames = FactorNames;

ExpectedMetadata.SubjectIndices = SubjectIndices;

ExpectedMetadata.FilterMethods = FilterMethods;

ExpectedMetadata.FilterCriteria = FilterCriteria;

ExpectedMetadata.FilterLabels = FilterLabels;


%% 5.3. Recover a compatible checkpoint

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

    % Validate all historical metadata fields.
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
            'Unexpected checkpoint dimensions: %s.',Field);
    end

    % Validate calibration summary dimensions.
    CalibrationFields = {'EffectiveK','RetainedPower'};

    for m = 1:numel(CalibrationFields)

        Field = CalibrationFields{m};

        assert(isequal(size(Results.(Field)), ...
            CalibrationDimensions), ...
            'Unexpected checkpoint dimensions: %s.',Field);
    end

    % Validate the completion and runtime vectors.
    assert(islogical(Results.Completed));

    assert(isequal(size(Results.Completed),[NumK,1]));

    assert(isequal(size(Results.Runtime),[NumK,1]));

    assert(all(isfinite( ...
        Results.Runtime(Results.Completed))));

    assert(all(Results.Runtime(Results.Completed) >= 0));

    % Completed cutoffs must form a contiguous prefix.
    NumCompleted = nnz(Results.Completed);

    ExpectedCompleted = false(NumK,1);

    ExpectedCompleted(1:NumCompleted) = true;

    assert(isequal(Results.Completed,ExpectedCompleted), ...
        'Checkpoint completion sequence is inconsistent.');

    StartK = find(~Results.Completed,1,'first');

    if isempty(StartK)

        fprintf('All Layer 6 cutoffs already completed.\n');

        clear ExecutionOpts;

        return;
    end

    fprintf('Resuming at K = %d.\n',KValues(StartK));

    clear Previous;

else


    %% 5.4. Initialize a new result structure

    Results = ExpectedMetadata;

    % Behavioral prediction results.
    Results.R2 = nan(ResultDimensions);

    Results.R2_Cova = nan(ResultDimensions);

    Results.LambdaOpt = nan(ResultDimensions);

    % Mean achieved bandwidth and retained power
    % across participants.
    Results.EffectiveK = nan(CalibrationDimensions);

    Results.RetainedPower = nan(CalibrationDimensions);

    % Track execution time and completed cutoffs.
    Results.Runtime = nan(NumK,1);

    Results.Completed = false(NumK,1);

    StartK = 1;
end



%% 6. Individualized connectome harmonics


%% 6.1. Structural connectivity

% Load normalized fiber density adjacency matrices.
% The original adjacency diagonal is retained.
Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,'NormalizedFiberDensity');

if ExecutionOpts.ValidationMode

    ValidationTrace.Adj = Adj;
end


%% 6.2. Harmonic bases and eigenvalues

HarmonicsTimer = tic;

U = cell(S,1);

LambdaAll = zeros(R,S);

for s = 1:S

    A = double(Adj{s});

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,'normalized',0);

    U{s} = GSPTB_ComputeSortedHarmonics( ...
        G,Info.Order);

    CurrentU = U{s};

    % Preserve the historical Rayleigh quotient
    % computation in the order of stored harmonics.
    Lambda = real(sum(CurrentU.*(G*CurrentU),1))';

    % Check that the stored harmonics diagonalize
    % the corresponding graph operator.
    Residual = norm( ...
        G*CurrentU-CurrentU.*Lambda','fro') / ...
        max(1,norm(G,'fro'));

    assert(Residual < 1e-6, ...
        ['Harmonic/operator mismatch for ' ...
         'participant %d: %.3e.'],s,Residual);

    assert(all(diff(Lambda) >= -1e-8), ...
        'Unsorted eigenvalues for participant %d.',s);

    assert(min(Lambda) > -1e-8, ...
        'Unexpected negative eigenvalues for participant %d.',s);

    % Retain the historical clipping of small
    % negative eigenvalues.
    LambdaAll(:,s) = max(Lambda,0);

    if mod(s,100) == 0 || s == S

        fprintf('Harmonics: %d/%d participants\n',s,S);
    end
end

if ExecutionOpts.ValidationMode

    ValidationTrace.U = U;

    ValidationTrace.LambdaAll = LambdaAll;
end

% Structural matrices are no longer required.
clear Adj A G Info CurrentU;

fprintf('Harmonic computation: %.2f seconds\n', ...
    toc(HarmonicsTimer));



%% 7. Graph Fourier coefficient and PSD caching

PreprocessingTimer = tic;

% Cache one Tclean-by-R single-precision matrix
% per participant and resting-state session.
XHatCache = cell(S,NumSessions);

% Cache one spectral power vector per participant
% and resting-state session.
PSDCache = zeros(R,S,NumSessions,'single');

for s = 1:S

    for session = 1:NumSessions

        VariableName = ['X_',Cfg.Tasks.Names{session}];

        X = Data.(VariableName){s};

        RunIndices = (session-1)*2+(1:2);

        FD = FDAll(:,s,RunIndices);

        % Scrub and concatenate both acquisitions,
        % then project onto individualized harmonics.
        XHat = GSPTB_ComputeGraphFourierCoefficients( ...
            U{s},X,FD,Cfg.Data.ScrubbingThreshold);

        % Compute spectral power before converting
        % the Fourier coefficients to single precision.
        %
        % Preserve the historical unnormalized sum
        % of squared centered Fourier coefficients.
        XHatCentered = XHat-mean(XHat,1);

        PSD = sum(XHatCentered.^2,1)';

        assert(all(isfinite(PSD)) && ...
            all(PSD >= 0) && sum(PSD) > 0, ...
            'Invalid PSD: participant %d, session %d.', ...
            s,session);

        % Retain the historical cache precision.
        XHatCache{s,session} = single(XHat);

        PSDCache(:,s,session) = single(PSD);
    end

    if mod(s,100) == 0 || s == S

        fprintf(['Spectral preprocessing: ' ...
            '%d/%d participants\n'],s,S);
    end
end

if ExecutionOpts.ValidationMode

    ValidationTrace.XHatCache = XHatCache;

    ValidationTrace.PSDCache = PSDCache;
end

% Original functional data are no longer required.
clear Data FDAll FD X XHat XHatCentered PSD;

fprintf('Spectral preprocessing: %.2f seconds\n', ...
    toc(PreprocessingTimer));



%% 8. Spectral filtering and behavioral prediction

NumKernelsComputed = 0;

% Allocate validation intermediates only for the
% reduced-cohort integration validation.
if ExecutionOpts.ValidationMode

    ValidationTrace.Filters = cell(NumK,1);

    ValidationTrace.Features = cell(NumK,1);

    ValidationTrace.Kernels = cell( ...
        NumK,NumSessions,NumDirections,NumFilters);

    ValidationTrace.EffectiveK = cell(NumK,1);

    ValidationTrace.RetainedPower = cell(NumK,1);

    ValidationTrace.TargetPower = cell(NumK,1);
end

for k = StartK:NumK

    K = KValues(k);

    CutoffTimer = tic;

    fprintf('\nProcessing K = %d (%d/%d)\n', ...
        K,k,NumK);


    %% 8.1. Feature and calibration allocation

    FC = cell(NumSessions,NumDirections,NumFilters);

    for f = 1:NumFilters

        for session = 1:NumSessions

            for direction = 1:NumDirections

                FC{session,direction,f} = ...
                    zeros(S,NumEdges,'single');
            end
        end
    end

    % Participant-level calibration summaries.
    EffectiveK = zeros( ...
        S,NumSessions,NumDirections,NumFilters);

    RetainedPower = zeros( ...
        S,NumSessions,NumDirections,NumFilters);

    if ExecutionOpts.ValidationMode

        % Store the actual double-precision filter
        % coefficients used for reconstruction.
        FilterWeights = zeros( ...
            R,S,NumSessions,NumDirections,NumFilters);

        TargetPowerAll = zeros( ...
            S,NumSessions,NumDirections);
    end


    %% 8.2. Filter calibration and FC extraction

    for s = 1:S

        CurrentU = double(U{s});

        Lambda = LambdaAll(:,s);

        for session = 1:NumSessions

            XHat = double(XHatCache{s,session});

            PSD = double(PSDCache(:,s,session));

            TotalPower = sum(PSD);


            %% 8.2.1. Reference rectangular filter power

            % Compute the retained power of the
            % corresponding rectangular filters.
            TargetPowerLow = ...
                sum(PSD(1:K))/TotalPower;

            TargetPowerHigh = ...
                sum(PSD(R-K+1:R))/TotalPower;

            if ExecutionOpts.ValidationMode

                TargetPowerAll(s,session,1) = ...
                    TargetPowerLow;

                TargetPowerAll(s,session,2) = ...
                    TargetPowerHigh;
            end


            %% 8.2.2. Smooth spectral filter calibration

            for f = 1:NumFilters

                Method = FilterMethods{f};

                Criterion = FilterCriteria{f};

                for direction = 1:NumDirections

                    Direction = DirectionLabels{direction};

                    % Select the corresponding
                    % rectangular reference power.
                    if direction == 1

                        TargetPower = TargetPowerLow;

                    else

                        TargetPower = TargetPowerHigh;
                    end

                    % Select the requested matching
                    % criterion.
                    if strcmp(Criterion,'indices')

                        Target = K;

                    else

                        Target = TargetPower;
                    end

                    % Compute the smooth spectral
                    % response using individual
                    % eigenvalues and session PSD.
                    [h,Info] = GSPTB_ComputeSpectralFilter( ...
                        Lambda,Method,Direction, ...
                        Criterion,Target,PSD);

                    assert(all(isfinite(h)) && ...
                        all(h >= 0) && all(h <= 1), ...
                        'Invalid filter coefficients.');


                    %% 8.2.3. Filtered functional connectivity

                    % Reconstruct the graph-filtered
                    % regional signal.
                    XFiltered = ...
                        GSPTB_ReconstructFilteredSignal( ...
                        CurrentU,XHat,h);

                    % Compute FC only, preserving the
                    % historical zero-variance convention.
                    F = GSPTB_ComputeRegionalFeatures( ...
                        XFiltered,{'fc'});

                    assert(all(isfinite(F(:))), ...
                        ['Nonfinite FC: participant %d, ' ...
                         'session %d, K %d, filter %d, ' ...
                         'direction %d.'], ...
                        s,session,K,f,direction);

                    % Retain the historical feature
                    % vectorization and precision.
                    FC{session,direction,f}(s,:) = ...
                        single(F(Mask));


                    %% 8.2.4. Achieved filter calibration

                    EffectiveK(s,session,direction,f) = ...
                        Info.EffectiveK;

                    RetainedPower(s,session,direction,f) = ...
                        Info.RetainedPower;

                    if ExecutionOpts.ValidationMode

                        FilterWeights(:,s,session, ...
                            direction,f) = h;
                    end
                end
            end
        end

        if mod(s,100) == 0 || s == S

            fprintf('Filtered FC: %d/%d participants\n', ...
                s,S);
        end
    end

    if ExecutionOpts.ValidationMode

        ValidationTrace.Filters{k} = FilterWeights;

        ValidationTrace.Features{k} = FC;

        ValidationTrace.EffectiveK{k} = EffectiveK;

        ValidationTrace.RetainedPower{k} = RetainedPower;

        ValidationTrace.TargetPower{k} = TargetPowerAll;
    end


    %% 8.3. Subject similarity kernels and prediction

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

        for f = 1:NumFilters

            for direction = 1:NumDirections

                fprintf(['Prediction: %s, %s, %s\n'], ...
                    Cfg.Tasks.Names{session}, ...
                    FilterLabels{f}, ...
                    DirectionLabels{direction});

                % Construct the historical Pearson
                % subject similarity kernel.
                [Ker,IsValid,Reason] = ...
                    GSPTB_ComputeSubjectSimilarityKernel( ...
                    FC{session,direction,f},'pearson');

                % Unlike Layer 7, invalid kernels
                % are not expected and cause execution
                % to stop.
                assert(IsValid, ...
                    ['Invalid kernel: session %d, K %d, ' ...
                     'filter %d, direction %d. %s'], ...
                    session,K,f,direction,Reason);

                if ExecutionOpts.ValidationMode

                    ValidationTrace.Kernels{ ...
                        k,session,direction,f} = Ker;
                end

                % Nested multi-target behavioral
                % prediction.
                Pred = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
                    Ker,B,PredOptsSession);

                % Preserve historical result dimensions
                % and indexing conventions.
                Results.R2(k,:,:,session,direction,f) = ...
                    reshape(Pred.R2, ...
                    1,NumOuter,NumFactors);

                Results.R2_Cova(k,:,:,session,direction,f) = ...
                    reshape(Pred.R2_Cova, ...
                    1,NumOuter,NumFactors);

                Results.LambdaOpt(k,:,:,session,direction,f) = ...
                    reshape(Pred.LambdaOpt, ...
                    1,NumOuter,NumFactors);

                % Preserve the historical arithmetic
                % mean across participants.
                Results.EffectiveK(k,session,direction,f) = ...
                    mean(EffectiveK(:,session,direction,f));

                Results.RetainedPower(k,session,direction,f) = ...
                    mean(RetainedPower(:,session,direction,f));

                NumKernelsComputed = NumKernelsComputed+1;
            end
        end
    end


    %% 8.4. Result storage and progress reporting

    Results.Runtime(k) = toc(CutoffTimer);

    Results.Completed(k) = true;

    fprintf('K = %d completed in %.2f seconds\n', ...
        K,Results.Runtime(k));

    % Checkpoint after every completed cutoff.
    save(OutputFile,'Results','PredOpts','Cfg','-v7.3');

    % Release feature matrices before allocating
    % those corresponding to the next cutoff.
    clear FC EffectiveK RetainedPower;

    if ExecutionOpts.ValidationMode

        clear FilterWeights TargetPowerAll;
    end
end



%% 9. Execution summary

ExpectedKernels = (NumK-StartK+1)* ...
    NumSessions*NumDirections*NumFilters;

assert(NumKernelsComputed == ExpectedKernels, ...
    'Unexpected number of computed kernels.');

assert(all(Results.Completed), ...
    'Not all spectral cutoffs were completed.');

fprintf('\nLayer 6 execution summary\n');

fprintf('Completed cutoffs: %d/%d\n', ...
    nnz(Results.Completed),NumK);

fprintf('Kernels computed during this execution: %d\n', ...
    NumKernelsComputed);

fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
    sum(Results.Runtime));

fprintf('Current execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));

fprintf('Results saved to:\n%s\n',OutputFile);



%% 10. Validation trace storage

% Validation intermediates are not included in
% the scientific result archive.
if ExecutionOpts.ValidationMode

    ValidationFile = fullfile( ...
        DataDirSave,'Layer6_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

% Prevent execution settings from persisting into
% a subsequent interactive execution.
clear ExecutionOpts;

fprintf('\nLayer 6 completed successfully.\n');