% Script_Layer1
%
% Description:
%   Paper 3 - Layer 1: Parcellation granularity.
%
%   Investigates the influence of cortical parcellation
%   granularity on behavioral prediction from low- and
%   high-frequency graph-filtered functional connectivity.
%
%   Four Lausanne 2018 parcellation scales are examined
%   using individualized connectome harmonics derived
%   from normalized fiber density and the symmetric
%   normalized graph Laplacian.
%
%   Common spectral fractions are used to facilitate
%   comparisons across parcellations with different
%   numbers of regions.
%
% Notes:
%   - Cortical and complete-atlas coverage are supported.
%   - Functional and structural data are loaded
%     separately for each parcellation scale.
%   - Historical spectral sampling is retained.
%   - Native numerical precision is preserved during
%     harmonic computation and rectangular filtering.
%   - FC feature matrices are stored in single precision.
%   - Subject similarity kernels are computed using
%     Pearson correlation in double precision.
%   - Identical archived family-aware prediction
%     partitions are used across all atlas scales.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Results are saved after each completed cutoff.
%   - Compatible incomplete runs can be resumed.
%
% Outputs:
%   Paper3_Scale1.mat
%   Paper3_Scale2.mat
%   Paper3_Scale3.mat
%   Paper3_Scale4.mat
%   Paper3_Scale1_WithSC.mat through
%   Paper3_Scale4_WithSC.mat
%
%   Each file contains Results, PredOpts and Cfg.
%
%   Prediction result dimensions:
%       Spectral fraction x outer split x behavioral
%       factor x session x filter direction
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



%% 2. Shared analysis configuration


%% 2.1. Base configuration

BaseCfg = GSPTB_Paper3Config();

BaseCfg.Atlas.IsCortexOnly = true;

BaseCfg.Atlas.RegionIndices = [];

% Reduced-cohort settings are permitted only during
% explicit integration validation.
if ExecutionOpts.ValidationMode

    BaseCfg.Data.ToLoad = ExecutionOpts.ToLoad;

    BaseCfg.Prediction.NumOuterSplits = ...
        ExecutionOpts.NumOuterSplits;

    BaseCfg.Prediction.NumInnerFolds = ...
        ExecutionOpts.NumInnerFolds;

    BaseCfg.Prediction.Lambda = ExecutionOpts.Lambda;
end


%% 2.2. Parcellation scales

if ~isfield(ExecutionOpts,'ScaleIndices')

    ExecutionOpts.ScaleIndices = 1:4;
end

if ~isfield(ExecutionOpts,'IsCortexOnly')

    ExecutionOpts.IsCortexOnly = [true,false];
end

validateattributes(ExecutionOpts.ScaleIndices,{'numeric'}, ...
    {'vector','nonempty','integer','>=',1,'<=',4});

validateattributes(ExecutionOpts.IsCortexOnly,{'logical'}, ...
    {'vector','nonempty'});

ScaleIndices = ExecutionOpts.ScaleIndices(:)';

CoverageOptions = ExecutionOpts.IsCortexOnly(:)';

assert(numel(unique(ScaleIndices)) == numel(ScaleIndices));

assert(numel(unique(CoverageOptions)) == numel(CoverageOptions));

ConfigurationScales = repmat(ScaleIndices,1,numel(CoverageOptions));

ConfigurationCoverage = repelem(CoverageOptions,numel(ScaleIndices));

NumScales = numel(ConfigurationScales);

% Historical cortical region counts.
ExpectedNumRegions = [68,114,216,446];

ExpectedFullRegions = [126,172,274,504];

% Historical cortical indices within each complete
% Lausanne 2018 parcellation.
ExpectedCorticalIndices = { ...
    [1:34,62:95], ...
    [1:57,85:141], ...
    [1:108,136:243], ...
    [1:223,251:473]};


%% 2.3. Structural connectivity property

% Normalized fiber density is retained across all
% parcellation scales.
PropertyIndex = ...
    BaseCfg.Structural.ReferencePropertyIndex;

assert(PropertyIndex == 3, ...
    'Unexpected reference structural property.');

assert(strcmp( ...
    BaseCfg.Structural.PropertyNames{PropertyIndex}, ...
    'NormalizedFiberDensity'));


%% 2.4. Common spectral fractions

SpectralFractions = ...
    BaseCfg.Filtering.SpectralFractions;

assert(isequal( ...
    SpectralFractions,0.025:0.025:1), ...
    'Unexpected historical spectral sampling.');

if ExecutionOpts.ValidationMode

    SpectralFractions = ...
        ExecutionOpts.SpectralFractions;
end

validateattributes(SpectralFractions,{'numeric'}, ...
    {'vector','real','finite','nonempty', ...
     'positive','<=',1});

SpectralFractions = SpectralFractions(:)';

assert(all(diff(SpectralFractions) > 0), ...
    'Spectral fractions must be strictly increasing.');

assert(SpectralFractions(end) == 1, ...
    'The complete spectrum must be included.');

NumK = numel(SpectralFractions);


%% 2.5. Behavioral prediction dimensions

FactorNames = BaseCfg.Behavior.Names;

NumFactors = numel(FactorNames);

NumOuter = BaseCfg.Prediction.NumOuterSplits;

NumSessions = numel(BaseCfg.Tasks.Names);

NumDirections = 2;

assert(isequal( ...
    BaseCfg.Tasks.Names,{'REST1','REST2'}));

assert(all(BaseCfg.Tasks.NumRuns == 2));

assert(NumSessions == 2);

DirectionLabels = {'low','high'};

ResultDimensions = [ ...
    NumK,NumOuter,NumFactors, ...
    NumSessions,NumDirections];


%% 2.6. Initialization summary

fprintf('Paper 3 - Layer 1: Parcellation granularity\n');

fprintf('Atlas configurations: %d\n',NumScales);

fprintf('Spectral fractions: %d\n',NumK);

fprintf('Structural property: %s\n', ...
    BaseCfg.Structural.PropertyNames{PropertyIndex});

fprintf('Resting-state sessions: %d\n',NumSessions);

fprintf('Filtering directions: %d\n',NumDirections);

fprintf('Behavioral targets: %d\n',NumFactors);

fprintf('Outer prediction splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n', ...
    BaseCfg.Prediction.NumInnerFolds);

fprintf('Regularization values: %d\n', ...
    numel(BaseCfg.Prediction.Lambda));



%% 3. Atlas-scale comparison

Results_Scale = struct();

NumCutoffsComputed = 0;

NumKernelsComputed = 0;

if ExecutionOpts.ValidationMode

    ValidationTrace.ScaleIndices = ScaleIndices;

    ValidationTrace.IsCortexOnly = CoverageOptions;

    ValidationTrace.SpectralFractions = ...
        SpectralFractions;

    ValidationTrace.PropertyIndex = PropertyIndex;

    ValidationTrace.Scales = struct();
end

for configuration = 1:NumScales

    scale = ConfigurationScales(configuration);

    IsCortexOnly = ConfigurationCoverage(configuration);

    ScaleTimer = tic;

    ScaleName = sprintf('Scale%d',scale);

    if ~IsCortexOnly

        ScaleName = [ScaleName,'_WithSC'];
    end

    fprintf('\n========================================\n');

    fprintf('Processing Lausanne %s\n',ScaleName);

    fprintf('========================================\n');


    %% 3.1. Scale-specific configuration

    % Start from the shared configuration rather
    % than modifying the preceding scale.
    Cfg = BaseCfg;

    Cfg.Atlas.Scale = scale;

    Cfg.Atlas.IsCortexOnly = IsCortexOnly;

    Cfg.Atlas.RegionIndices = [];

    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    R = Cfg.Atlas.NumRegions;

    if IsCortexOnly

        ExpectedR = ExpectedNumRegions(scale);

        ExpectedIndices = ExpectedCorticalIndices{scale};

    else

        ExpectedR = ExpectedFullRegions(scale);

        ExpectedIndices = 1:ExpectedR;
    end

    assert(R == ExpectedR,'Unexpected number of regions.');

    assert(isequal(Cfg.Atlas.RegionIndices(:), ...
        ExpectedIndices(:)),'Unexpected region ordering.');


    %% 3.2. Scale-specific spectral cutoffs

    % Retain the historical mapping from common
    % spectral fractions to absolute cutoffs.
    KValues = round(SpectralFractions*R);

    KValues = max(KValues,1);

    assert(numel(unique(KValues)) == NumK, ...
        'Duplicate spectral cutoffs at scale %d.',scale);

    assert(all(KValues <= R));

    assert(KValues(end) == R);

    ActualSpectralFractions = KValues/R;

    % Store the settings actually used for this scale.
    Cfg.Filtering.SpectralFractions = ...
        SpectralFractions;

    Cfg.Filtering.KValues = KValues;


    %% 3.3. Functional and behavioral data

    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    S = Data.NumSubjects;

    SubjectIndices = Data.SubjectIndices;

    assert(Data.NumRegions == R);

    assert(isequal( ...
        Data.RegionIndices(:), ...
        Cfg.Atlas.RegionIndices(:)));

    FDAll = Data.FramewiseDisplacement;

    B = zeros(S,NumFactors);

    for t = 1:NumFactors

        B(:,t) = double( ...
            Data.FactorScores.(FactorNames{t})(:));
    end

    assert(all(isfinite(B(:))));


    %% 3.4. Shared prediction settings

    PredOpts = struct();

    PredOpts.NumOuterSplits = ...
        Cfg.Prediction.NumOuterSplits;

    PredOpts.NumInnerFolds = ...
        Cfg.Prediction.NumInnerFolds;

    PredOpts.LeftOutFraction = ...
        Cfg.Prediction.LeftOutFraction;

    PredOpts.Lambda = Cfg.Prediction.Lambda;

    PredOpts.FamilyKernel = Data.FamilyKernel;

    % Retain the historical FD adjustment.
    PredOpts.IncludeIntercept = false;

    % Compute session-specific mean FD, including
    % frames subsequently removed by scrubbing.
    PredOpts.Covariate_REST1 = reshape( ...
        mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

    PredOpts.Covariate_REST2 = reshape( ...
        mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);

    assert(all(isfinite(PredOpts.Covariate_REST1)));

    assert(all(isfinite(PredOpts.Covariate_REST2)));


    %% 3.5. Prediction partitions

    if ExecutionOpts.ValidationMode

        PredOpts.Splits = ExecutionOpts.Splits;

        SplitInfo = [];

    else

        [PredOpts.Splits,SplitInfo] = ...
            GSPTB_LoadPredictionSplits(Cfg,Data,Root);
    end

    % Verify that participant identities, behavioral
    % targets and prediction settings are identical
    % across all parcellation scales.
    if configuration == 1

        ReferenceSubjectIndices = SubjectIndices;

        ReferenceB = B;

        ReferencePredOpts = PredOpts;

    else

        assert(isequal( ...
            SubjectIndices,ReferenceSubjectIndices), ...
            'Participant ordering differs across scales.');

        assert(isequaln(B,ReferenceB), ...
            'Behavioral targets differ across scales.');

        assert(isequaln( ...
            PredOpts,ReferencePredOpts), ...
            'Prediction settings differ across scales.');
    end


    %% 3.6. FC feature configuration

    Mask = triu(true(R),1);

    NumEdges = nnz(Mask);

    fprintf('Participants: %d\n',S);

    fprintf('Regions: %d\n',R);

    fprintf('FC features: %d\n',NumEdges);

    fprintf('K range: %d-%d (%d values)\n', ...
        KValues(1),KValues(end),NumK);


    %% 3.7. Output filename and expected metadata

    OutputFile = fullfile(DataDirSave, ...
        ['Paper3_',ScaleName,'.mat']);

    ExpectedMetadata = struct();

    ExpectedMetadata.Scale = scale;

    ExpectedMetadata.NumRegions = R;

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.TargetSpectralFractions = ...
        SpectralFractions;

    ExpectedMetadata.ActualSpectralFractions = ...
        ActualSpectralFractions;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = SubjectIndices;


    %% 3.8. Result initialization and checkpoint recovery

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

        % Validate historical result metadata.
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

            fprintf('Parcellation scale already completed.\n');

            Results_Scale.(ScaleName) = Results;

            % Release scale-specific input data.
            clear Data FDAll Geometry;

            continue;
        end

        fprintf('Resuming at K = %d.\n',KValues(StartK));

    else

        Results = ExpectedMetadata;

        Results.R2 = nan(ResultDimensions);

        Results.R2_Cova = nan(ResultDimensions);

        Results.LambdaOpt = nan(ResultDimensions);

        Results.Runtime = nan(NumK,1);

        Results.Completed = false(NumK,1);

        StartK = 1;
    end


    %% 3.9. Structural connectivity loading

    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyIndex);

    if ExecutionOpts.ValidationMode

        ScaleTrace = struct();

        ScaleTrace.SubjectIndices = SubjectIndices;

        ScaleTrace.RegionIndices = Data.RegionIndices;

        ScaleTrace.NumRegions = R;

        ScaleTrace.KValues = KValues;

        ScaleTrace.TargetSpectralFractions = ...
            SpectralFractions;

        ScaleTrace.ActualSpectralFractions = ...
            ActualSpectralFractions;

        ScaleTrace.B = B;

        ScaleTrace.FamilyKernel = PredOpts.FamilyKernel;

        ScaleTrace.Covariate_REST1 = ...
            PredOpts.Covariate_REST1;

        ScaleTrace.Covariate_REST2 = ...
            PredOpts.Covariate_REST2;

        ScaleTrace.Splits = PredOpts.Splits;

        ScaleTrace.Adj = Adj;
    end


    %% 3.10. Individualized connectome harmonics

    HarmonicsTimer = tic;

    U = cell(S,1);

    Lambda = cell(S,1);

    if ExecutionOpts.ValidationMode

        ScaleTrace.L = cell(S,1);
    end

    for s = 1:S

        % Preserve native adjacency precision and
        % the historical normalized Laplacian.
        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        [U{s},Lambda{s}] = ...
            GSPTB_ComputeSortedHarmonics(L);

        if ExecutionOpts.ValidationMode

            ScaleTrace.L{s} = L;
        end

        if mod(s,100) == 0 || s == S

            fprintf('Harmonics: %d/%d participants\n',s,S);
        end
    end

    if ExecutionOpts.ValidationMode

        ScaleTrace.U = U;

        ScaleTrace.Lambda = Lambda;

        ScaleTrace.Features = cell(NumK,1);

        ScaleTrace.Kernels = cell( ...
            NumK,NumSessions,NumDirections);
    end

    clear Adj L;

    fprintf('Harmonic computation: %.2f seconds\n', ...
        toc(HarmonicsTimer));


    %% 3.11. Spectral cutoff loop

    for k = StartK:NumK

        K = KValues(k);

        CutoffTimer = tic;

        fprintf(['\nProcessing K = %d/%d ' ...
            '(%.1f%% of spectrum; %d/%d)\n'], ...
            K,R,100*SpectralFractions(k),k,NumK);


        %% 3.11.1. FC feature allocation

        FC = cell(NumSessions,NumDirections);

        for session = 1:NumSessions

            for direction = 1:NumDirections

                FC{session,direction} = ...
                    zeros(S,NumEdges,'single');
            end
        end


        %% 3.11.2. Filtered FC computation

        for s = 1:S

            CurrentU = U{s};

            for session = 1:NumSessions

                VariableName = ...
                    ['X_',Cfg.Tasks.Names{session}];

                X = Data.(VariableName){s};

                RunIndices = (session-1)*2+(1:2);

                FD = FDAll(:,s,RunIndices);

                % Retain the historical rectangular
                % filtering procedure and native
                % numerical precision.
                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    CurrentU,X,FD,K, ...
                    Cfg.Data.ScrubbingThreshold);

                assert(all(isfinite(FL(:))) && ...
                    all(isfinite(FH(:))), ...
                    ['Nonfinite FC: scale %d, ' ...
                     'participant %d, session %d, K %d.'], ...
                    scale,s,session,K);

                FC{session,1}(s,:) = single(FL(Mask));

                FC{session,2}(s,:) = single(FH(Mask));
            end

            if mod(s,100) == 0 || s == S

                fprintf('Filtered FC: %d/%d participants\n', ...
                    s,S);
            end
        end

        if ExecutionOpts.ValidationMode

            ScaleTrace.Features{k} = FC;
        end


        %% 3.11.3. Subject similarity kernels and prediction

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

                fprintf('Prediction: %s, %s\n', ...
                    Cfg.Tasks.Names{session}, ...
                    DirectionLabels{direction});

                [Ker,IsValid,Reason] = ...
                    GSPTB_ComputeSubjectSimilarityKernel( ...
                    FC{session,direction},'pearson');

                assert(IsValid, ...
                    ['Invalid kernel: scale %d, ' ...
                     'session %d, K %d, direction %d. %s'], ...
                    scale,session,K,direction,Reason);

                if ExecutionOpts.ValidationMode

                    ScaleTrace.Kernels{ ...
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

                NumKernelsComputed = NumKernelsComputed+1;
            end
        end


        %% 3.11.4. Result storage and progress reporting

        Results.Runtime(k) = toc(CutoffTimer);

        Results.Completed(k) = true;

        NumCutoffsComputed = NumCutoffsComputed+1;

        fprintf('K = %d completed in %.2f seconds\n', ...
            K,Results.Runtime(k));

        save(OutputFile,'Results','PredOpts','Cfg','-v7.3');

        clear FC FL FH Ker Pred;
    end


    %% 3.12. Scale completion

    assert(all(Results.Completed), ...
        'Not all spectral cutoffs were completed.');

    Results_Scale.(ScaleName) = Results;

    if ExecutionOpts.ValidationMode

        ValidationTrace.Scales.(ScaleName) = ScaleTrace;

        clear ScaleTrace;
    end

    fprintf('\n%s completed.\n',ScaleName);

    fprintf('Completed cutoffs: %d/%d\n', ...
        nnz(Results.Completed),NumK);

    fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
        sum(Results.Runtime));

    fprintf('Current scale execution: %.2f seconds\n', ...
        toc(ScaleTimer));

    fprintf('Results saved to:\n%s\n',OutputFile);

    % Release scale-specific data before loading
    % the next parcellation.
    clear Data FDAll Geometry;
    clear U Lambda CurrentU X FD Mask;
end



%% 4. Execution summary

ExpectedKernels = NumCutoffsComputed* ...
    NumSessions*NumDirections;

assert(NumKernelsComputed == ExpectedKernels, ...
    'Unexpected number of computed kernels.');

TotalCutoffRuntime = 0;

for configuration = 1:NumScales

    scale = ConfigurationScales(configuration);

    IsCortexOnly = ConfigurationCoverage(configuration);

    ScaleName = sprintf('Scale%d',scale);

    if ~IsCortexOnly

        ScaleName = [ScaleName,'_WithSC'];
    end

    assert(isfield(Results_Scale,ScaleName));

    CurrentResults = Results_Scale.(ScaleName);

    assert(all(CurrentResults.Completed), ...
        'Incomplete parcellation scale: %d.',scale);

    TotalCutoffRuntime = TotalCutoffRuntime+ ...
        sum(CurrentResults.Runtime);
end

fprintf('\nLayer 1 execution summary\n');

fprintf('Completed parcellation scales: %d/%d\n', ...
    numel(fieldnames(Results_Scale)),NumScales);

fprintf('Cutoffs computed during this execution: %d\n', ...
    NumCutoffsComputed);

fprintf('Kernels computed during this execution: %d\n', ...
    NumKernelsComputed);

fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
    TotalCutoffRuntime);

fprintf('Current execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));



%% 5. Validation trace storage

if ExecutionOpts.ValidationMode

    ValidationFile = fullfile( ...
        DataDirSave,'Layer1_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

% Prevent execution settings from persisting into
% a subsequent interactive execution.
clear ExecutionOpts;

fprintf('\nLayer 1 completed successfully.\n');