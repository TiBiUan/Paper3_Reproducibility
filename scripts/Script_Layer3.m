% Script_Layer3
%
% Description:
%   Paper 3 - Layer 3: Harmonic basis selection.
%
%   Investigates the predictive utility of population-
%   level and shuffled individualized connectome
%   harmonics relative to individualized harmonics.
%
%   Population connectomes are constructed exclusively
%   from the outer training participants using four
%   combinations of topology and weight estimation.
%
%   Shuffled individualized harmonics are assigned
%   through deterministic derangements performed
%   separately within each outer training and test
%   partition.
%
%   Functional data remain subject-specific in all
%   configurations.
%
% Notes:
%   - Lausanne 2018 scale 3, cortex only.
%   - Normalized fiber density.
%   - Symmetric normalized graph Laplacian.
%   - The individualized reference is provided by
%     Layer 2 (NormalizedFiberDensity).
%   - Population adjacency matrices are converted
%     to double precision before averaging.
%   - Native adjacency precision is retained for
%     shuffled individualized harmonics.
%   - Historical rectangular filtering is retained.
%   - FC features are stored in single precision.
%   - Prediction kernels are computed in double
%     precision using Pearson correlation.
%   - Prediction is performed separately for each
%     outer split.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Shuffled donor assignments remain fixed across
%     cutoffs, sessions and behavioral targets.
%   - Results are saved after each completed
%     combination of cutoff and outer split.
%   - Compatible incomplete runs can be resumed.
%
% Outputs:
%   Paper3_Population_AllEdges_AllValues.mat
%   Paper3_Population_AllEdges_NonZeroValues.mat
%   Paper3_Population_ConsensusEdges_AllValues.mat
%   Paper3_Population_ConsensusEdges_NonZeroValues.mat
%   Paper3_ShuffledIndividual_RealizationXX.mat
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
%   GSPTB_ComputePopulationConnectome
%   GSPTB_GetPopulationConnectomeHarmonics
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

% Population construction methods to execute.
% Use [] to disable population-level analyses.
if ~isfield(ExecutionOpts,'PopulationMethods')

    ExecutionOpts.PopulationMethods = [1,3];
end

% Shuffled realizations to execute.
% Use [] to disable shuffled analyses.
if ~isfield(ExecutionOpts,'ShuffledRealizations')

    ExecutionOpts.ShuffledRealizations = 1;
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

dist = Geometry.RegionDistances;

hemiid = Geometry.HemiID;

assert(isequal(size(dist),[R,R]));

assert(all(isfinite(dist(:))));

assert(numel(hemiid) == R);

assert(all(ismember(hemiid(:),[1,2])));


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

CompletionDimensions = [NumK,NumOuter];



%% 4. Harmonic basis configurations


%% 4.1. Population construction methods

PopulationNames = { ...
    'AllEdges_AllValues', ...
    'AllEdges_NonZeroValues', ...
    'ConsensusEdges_AllValues', ...
    'ConsensusEdges_NonZeroValues'};

PopulationMethods = ...
    ExecutionOpts.PopulationMethods;

if ~isempty(PopulationMethods)

    validateattributes(PopulationMethods, ...
        {'numeric'}, ...
        {'vector','real','finite','integer', ...
         '>=',1,'<=',4});

    PopulationMethods = PopulationMethods(:)';

    assert(numel(unique(PopulationMethods)) == ...
        numel(PopulationMethods));
end

% Historical number of distance bins.
nbins = 20;


%% 4.2. Shuffled individualized realizations

ShuffledRealizations = ...
    ExecutionOpts.ShuffledRealizations;

if ~isempty(ShuffledRealizations)

    validateattributes(ShuffledRealizations, ...
        {'numeric'}, ...
        {'vector','real','finite','integer', ...
         'positive'});

    ShuffledRealizations = ...
        ShuffledRealizations(:)';

    assert(numel(unique(ShuffledRealizations)) == ...
        numel(ShuffledRealizations));
end

SeedBase = 271828;

if ~isempty(ShuffledRealizations)

    assert(SeedBase+ ...
        max(ShuffledRealizations)*NumOuter ...
        <= 2^32-1);
end


%% 4.3. Consolidated configuration list

Configurations = struct( ...
    'Type',{}, ...
    'Index',{}, ...
    'Name',{}, ...
    'OutputFilename',{});

for p = PopulationMethods

    c = numel(Configurations)+1;

    Configurations(c).Type = 'population';

    Configurations(c).Index = p;

    Configurations(c).Name = PopulationNames{p};

    Configurations(c).OutputFilename = sprintf( ...
        'Paper3_Population_%s.mat', ...
        PopulationNames{p});
end

for realization = ShuffledRealizations

    c = numel(Configurations)+1;

    Configurations(c).Type = 'shuffled';

    Configurations(c).Index = realization;

    Configurations(c).Name = sprintf( ...
        'ShuffledIndividual_Realization%02d', ...
        realization);

    Configurations(c).OutputFilename = sprintf( ...
        'Paper3_ShuffledIndividual_Realization%02d.mat', ...
        realization);
end

NumConfigurations = numel(Configurations);

assert(NumConfigurations > 0, ...
    'No harmonic basis configuration was selected.');



%% 5. Structural connectivity and individual harmonics


%% 5.1. Structural connectivity loading

PropertyIndex = ...
    Cfg.Structural.ReferencePropertyIndex;

assert(PropertyIndex == 3);

assert(strcmp( ...
    Cfg.Structural.PropertyNames{PropertyIndex}, ...
    'NormalizedFiberDensity'));

Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,PropertyIndex);


%% 5.2. Individualized harmonics for shuffled analyses

U = cell(S,1);

Lambda = cell(S,1);

if ~isempty(ShuffledRealizations)

    HarmonicsTimer = tic;

    if ExecutionOpts.ValidationMode

        IndividualL = cell(S,1);
    end

    for s = 1:S

        % Retain native structural precision.
        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        [U{s},Lambda{s}] = ...
            GSPTB_ComputeSortedHarmonics(L);

        if ExecutionOpts.ValidationMode

            IndividualL{s} = L;
        end

        if mod(s,100) == 0 || s == S

            fprintf('Individual harmonics: %d/%d\n', ...
                s,S);
        end
    end

    fprintf('Individual harmonics: %.2f seconds\n', ...
        toc(HarmonicsTimer));
end

clear L;


%% 5.3. Double-precision population inputs

if ~isempty(PopulationMethods)

    % The historical population script explicitly
    % converted every adjacency matrix to double.
    AdjPopulation = cellfun( ...
        @double,Adj,'UniformOutput',false);

else

    AdjPopulation = {};
end


%% 5.4. Validation trace initialization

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

    ValidationTrace.dist = dist;

    ValidationTrace.hemiid = hemiid;

    ValidationTrace.nbins = nbins;

    ValidationTrace.Adj = Adj;

    ValidationTrace.AdjPopulation = AdjPopulation;

    ValidationTrace.Configurations = Configurations;

    ValidationTrace.SeedBase = SeedBase;

    if ~isempty(ShuffledRealizations)

        ValidationTrace.IndividualL = IndividualL;

        ValidationTrace.IndividualU = U;

        ValidationTrace.IndividualLambda = Lambda;

        clear IndividualL;
    end

    ValidationTrace.Bases = struct();
end

clear Adj;



%% 6. Execution summary

fprintf('\nPaper 3 - Layer 3: Harmonic basis selection\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('FC features: %d\n',NumEdges);

fprintf('Population methods: %d\n', ...
    numel(PopulationMethods));

fprintf('Shuffled realizations: %d\n', ...
    numel(ShuffledRealizations));

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Outer splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n', ...
    PredOpts.NumInnerFolds);

fprintf('Regularization values: %d\n', ...
    numel(PredOpts.Lambda));

fprintf('Total cutoff/split configurations: %d\n', ...
    NumConfigurations*NumK*NumOuter);

NumConfigurationsComputed = 0;

NumKernelsComputed = 0;

TotalCutoffRuntime = 0;



%% 7. Harmonic basis comparison

for c = 1:NumConfigurations

    ConfigurationTimer = tic;

    CurrentConfiguration = Configurations(c);

    ConfigurationName = CurrentConfiguration.Name;

    IsPopulation = strcmp( ...
        CurrentConfiguration.Type,'population');

    fprintf('\n========================================\n');

    fprintf('Configuration: %s\n',ConfigurationName);

    fprintf('========================================\n');

    OutputFile = fullfile(DataDirSave, ...
        CurrentConfiguration.OutputFilename);


    %% 7.1. Expected historical metadata

    ExpectedMetadata = struct();

    if IsPopulation

        p = CurrentConfiguration.Index;

        ExpectedMetadata.BasisType = ...
            'PopulationFromOuterTraining';

        ExpectedMetadata.PopulationMethod = p;

        ExpectedMetadata.PopulationName = ...
            PopulationNames{p};

        ExpectedMetadata.PropertyIndex = ...
            PropertyIndex;

        % Additional explicit construction metadata.
        ExpectedMetadata.NumDistanceBins = nbins;

    else

        realization = CurrentConfiguration.Index;

        ExpectedMetadata.BasisType = ...
            'ShuffledIndividualWithinOuterPartition';

        ExpectedMetadata.Realization = realization;

        ExpectedMetadata.SeedBase = SeedBase;
    end

    ExpectedMetadata.KValues = KValues;

    ExpectedMetadata.FactorNames = FactorNames;

    ExpectedMetadata.SubjectIndices = SubjectIndices;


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
            size(Results.Completed),CompletionDimensions));

        assert(isequal( ...
            size(Results.Runtime),CompletionDimensions));

        assert(all(isfinite( ...
            Results.Runtime(Results.Completed))));

        assert(all( ...
            Results.Runtime(Results.Completed) >= 0));

        % The execution order is outer split first,
        % with spectral cutoffs processed within
        % each outer split.
        CompletedVector = Results.Completed(:);

        NumCompleted = nnz(CompletedVector);

        ExpectedCompleted = false( ...
            NumK*NumOuter,1);

        ExpectedCompleted(1:NumCompleted) = true;

        assert(isequal( ...
            CompletedVector,ExpectedCompleted), ...
            'Checkpoint completion sequence is inconsistent.');

        if ~IsPopulation

            assert(isfield(Results,'DonorIndex'));

            assert(isequal( ...
                size(Results.DonorIndex),[S,NumOuter]));
        end

        clear Previous;

        fprintf('Recovered configurations: %d/%d\n', ...
            NumCompleted,NumK*NumOuter);

    else

        Results = ExpectedMetadata;

        Results.R2 = nan(ResultDimensions);

        Results.R2_Cova = nan(ResultDimensions);

        Results.LambdaOpt = nan(ResultDimensions);

        Results.Runtime = nan(CompletionDimensions);

        Results.Completed = false(CompletionDimensions);

        if ~IsPopulation

            Results.DonorIndex = nan(S,NumOuter);
        end
    end


    %% 7.3. Configuration-specific validation trace

    if ExecutionOpts.ValidationMode

        BasisTrace = struct();

        BasisTrace.Type = CurrentConfiguration.Type;

        BasisTrace.Index = CurrentConfiguration.Index;

        BasisTrace.Features = cell(NumK,NumOuter);

        BasisTrace.Kernels = cell( ...
            NumK,NumOuter,NumSessions,NumDirections);

        if IsPopulation

            BasisTrace.A = cell(NumOuter,1);

            BasisTrace.L = cell(NumOuter,1);

            BasisTrace.U = cell(NumOuter,1);

            BasisTrace.Lambda = cell(NumOuter,1);

        else

            BasisTrace.DonorIndex = nan(S,NumOuter);
        end
    end


    %% 7.4. Outer prediction split loop

    for no = 1:NumOuter

        fprintf('\nOuter split %d/%d\n',no,NumOuter);


        %% 7.4.1. Outer partition definitions

        TrainSubjects = PredOpts.Splits.tt{no};

        TestSubjects = PredOpts.Splits.leftout{no};

        if islogical(TrainSubjects)

            TrainSubjects = find(TrainSubjects);
        end

        if islogical(TestSubjects)

            TestSubjects = find(TestSubjects);
        end

        TrainSubjects = TrainSubjects(:);

        TestSubjects = TestSubjects(:);

        assert(isempty(intersect( ...
            TrainSubjects,TestSubjects)));

        assert(isequal(sort( ...
            [TrainSubjects;TestSubjects]),(1:S)'));


        assert(~any(PredOpts.FamilyKernel( ...
            TrainSubjects,TestSubjects),'all'));


        %% 7.4.2. Shuffled donor assignment

        if ~IsPopulation

            % Use the historical local random stream
            % and seed formula.
            stream = RandStream('mt19937ar','Seed', ...
                SeedBase+(realization-1)*NumOuter+no);

            donor = nan(S,1);

            % Preserve the order of random-number
            % generation: training partition first.
            donor(TrainSubjects) = ...
                DerangeGroup(TrainSubjects,stream);

            donor(TestSubjects) = ...
                DerangeGroup(TestSubjects,stream);

            assert(all(isfinite(donor)));

            assert(all(donor ~= (1:S)'));

            assert(isequal( ...
                sort(donor(TrainSubjects)), ...
                sort(TrainSubjects)));

            assert(isequal( ...
                sort(donor(TestSubjects)), ...
                sort(TestSubjects)));

            if all(isnan(Results.DonorIndex(:,no)))

                assert(~any(Results.Completed(:,no)), ...
                    'Missing donor assignment for completed split.');

                Results.DonorIndex(:,no) = donor;

            else

                assert(isequal( ...
                    Results.DonorIndex(:,no),donor), ...
                    ['Saved donor assignment differs ' ...
                     'from regenerated assignment.']);
            end

            if ExecutionOpts.ValidationMode

                BasisTrace.DonorIndex(:,no) = donor;
            end
        end


        %% 7.4.3. Checkpoint completion check

        StartK = find( ...
            ~Results.Completed(:,no),1,'first');

        if isempty(StartK)

            fprintf('Outer split already completed.\n');

            continue;
        end


        %% 7.4.4. Population harmonic basis

        if IsPopulation

            % Only outer training structural
            % connectomes contribute to the basis.
            A_Pop = GSPTB_ComputePopulationConnectome( ...
                AdjPopulation,TrainSubjects,p, ...
                dist,hemiid,nbins);

            H = GSPTB_GetPopulationConnectomeHarmonics( ...
                A_Pop);

            Upop = H.U;

            assert(isequal(size(Upop),[R,R]));

            assert(all(isfinite(Upop(:))));

            if ExecutionOpts.ValidationMode

                BasisTrace.A{no} = A_Pop;

                BasisTrace.L{no} = H.L;

                BasisTrace.U{no} = H.U;

                BasisTrace.Lambda{no} = H.Lambda;
            end

            clear A_Pop H;
        end


        %% 7.5. Spectral cutoff loop

        for k = StartK:NumK

            K = KValues(k);

            CutoffTimer = tic;

            fprintf('K = %d (%d/%d)\n',K,k,NumK);


            %% 7.5.1. FC feature allocation

            FC = cell(NumSessions,NumDirections);

            for session = 1:NumSessions

                for direction = 1:NumDirections

                    FC{session,direction} = ...
                        zeros(S,NumEdges,'single');
                end
            end


            %% 7.5.2. Filtered FC computation

            for s = 1:S

                if IsPopulation

                    CurrentU = Upop;

                else

                    CurrentU = U{donor(s)};
                end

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
                        ['Nonfinite FC: outer=%d, K=%d, ' ...
                         'subject=%d, session=%d.'], ...
                        no,K,s,session);

                    FC{session,1}(s,:) = ...
                        single(FL(Mask));

                    FC{session,2}(s,:) = ...
                        single(FH(Mask));
                end
            end

            if ExecutionOpts.ValidationMode

                BasisTrace.Features{k,no} = FC;
            end


            %% 7.5.3. Subject kernels and prediction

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
                        ['Invalid kernel: outer=%d, K=%d, ' ...
                         'session=%d, direction=%d. %s'], ...
                        no,K,session,direction,Reason);

                    if ExecutionOpts.ValidationMode

                        BasisTrace.Kernels{ ...
                            k,no,session,direction} = Ker;
                    end

                    % Evaluate only the current
                    % outer prediction split.
                    Pred = ...
                        GSPTB_KernelRidgeRegression_MultiTarget( ...
                        Ker,B,PredOptsSession,no);

                    Results.R2(k,no,:,session,direction) = ...
                        reshape(Pred.R2(no,:), ...
                        1,1,NumFactors);

                    Results.R2_Cova(k,no,:,session,direction) = ...
                        reshape(Pred.R2_Cova(no,:), ...
                        1,1,NumFactors);

                    Results.LambdaOpt(k,no,:,session,direction) = ...
                        reshape(Pred.LambdaOpt(no,:), ...
                        1,1,NumFactors);

                    NumKernelsComputed = ...
                        NumKernelsComputed+1;
                end
            end


            %% 7.5.4. Result storage

            Results.Runtime(k,no) = toc(CutoffTimer);

            Results.Completed(k,no) = true;

            NumConfigurationsComputed = ...
                NumConfigurationsComputed+1;

            fprintf('K = %d completed in %.2f seconds\n', ...
                K,Results.Runtime(k,no));

            save(OutputFile, ...
                'Results','PredOpts','Cfg','-v7.3');

            clear FC FL FH Ker Pred;
        end


        %% 7.6. Outer split completion

        assert(all(Results.Completed(:,no)));

        fprintf('Outer split %d completed.\n',no);

        clear Upop CurrentU;
    end


    %% 7.7. Configuration completion

    assert(all(Results.Completed(:)));

    if ~IsPopulation

        assert(all(isfinite(Results.DonorIndex(:))));
    end

    if ExecutionOpts.ValidationMode

        ValidationTrace.Bases.(ConfigurationName) = ...
            BasisTrace;

        clear BasisTrace;
    end

    CurrentRuntime = sum(Results.Runtime(:));

    TotalCutoffRuntime = ...
        TotalCutoffRuntime+CurrentRuntime;

    fprintf('\nConfiguration completed: %s\n', ...
        ConfigurationName);

    fprintf('Completed cutoff/split combinations: %d/%d\n', ...
        nnz(Results.Completed),NumK*NumOuter);

    fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
        CurrentRuntime);

    fprintf('Current execution time: %.2f seconds\n', ...
        toc(ConfigurationTimer));

    fprintf('Results saved to:\n%s\n',OutputFile);
end



%% 8. Global execution summary

ExpectedKernels = NumConfigurationsComputed* ...
    NumSessions*NumDirections;

assert(NumKernelsComputed == ExpectedKernels);

fprintf('\nLayer 3 execution summary\n');

fprintf('Completed harmonic configurations: %d/%d\n', ...
    NumConfigurations,NumConfigurations);

fprintf('Cutoff/split combinations computed: %d\n', ...
    NumConfigurationsComputed);

fprintf('Kernels computed during this execution: %d\n', ...
    NumKernelsComputed);

fprintf('Cumulative cutoff runtime: %.2f seconds\n', ...
    TotalCutoffRuntime);

fprintf('Current execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));



%% 9. Validation trace storage

if ExecutionOpts.ValidationMode

    ValidationFile = fullfile( ...
        DataDirSave,'Layer3_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

clear ExecutionOpts;

fprintf('\nLayer 3 completed successfully.\n');



%% Local function - Historical donor derangement

function donor = DerangeGroup(group,stream)

    % Preserve the historical derangement algorithm:
    % randomly order the participants and circularly
    % shift this ordering by a nonzero offset.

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