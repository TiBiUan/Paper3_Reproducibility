function Stats = Paper3_StatisticsIntegrated( ...
    LayerStats,StructureFunctionStats)
% Paper3_StatisticsIntegrated
%
% Syntax
% ------
%   Stats = Paper3_StatisticsIntegrated( ...
%       LayerStats,StructureFunctionStats)
%
% Description
% -----------
%   Assemble the integrated structure-function-
%   behavior forest and the extended behavioral
%   forest for Paper 3.
%
%   Preserve the historical configuration selection
%   while using the revised layer-specific statistical
%   outputs and participant-level structure-function
%   similarity descriptors.
%
%   Structural and functional dissimilarities are
%   obtained as one minus normalized similarity AUC.
%
%   Affinity kernel summaries are computed by averaging
%   the eight constituent configurations within each
%   participant before across-participant aggregation.
%
%   Behavioral contrasts, confidence intervals,
%   corrected p-values and cross-session reporting
%   decisions are inherited from upstream analyses.
%
% Inputs
% ------
%   LayerStats
%       Seven-element cell vector containing the
%       outputs of Paper3_StatisticsLayer1 through
%       Paper3_StatisticsLayer7, in layer order.
%
%   StructureFunctionStats
%       Four-element cell vector containing the
%       outputs of Paper3_SummarizeStructureFunction
%       for Layers 2 through 5, in layer order.
%
% Outputs
% -------
%   Stats
%       Structure containing:
%
%       Metadata
%           Analysis conventions and dimensions.
%
%       ConfigurationMetadata
%           Historical inventory of 27 selected
%           behavioral contrasts, including their
%           structure-function source configurations.
%
%       SubjectIndices
%           Ordered participant identifiers.
%
%       IndividualStructure
%           Participant-level structural distances.
%
%       IndividualFunction
%           Participant-level functional distances.
%
%       StructuralSummary
%           Across-participant structural means,
%           quartiles and coverage.
%
%       FunctionalSummary
%           Across-participant functional means,
%           quartiles and coverage.
%
%       ForestSummary
%           Integrated structure-function-behavior
%           forest containing 56 rows.
%
%       ExtendedBehaviorForest
%           Extended behavioral forest containing
%           108 rows.
%
%       Coverage
%           Valid and missing participant counts
%           for every structural and functional
%           summary.
%
%       Verification
%           Assembly and consistency diagnostics.
%
%       Notes
%           Additional methodological information.
%
% Notes
% -----
%   - The integrated forest contains 14 alternatives
%     from Layers 2 through 5.
%
%   - The extended forest contains 27 contrasts
%     from Layers 1 through 7.
%
%   - Structural summaries are session-independent.
%
%   - Functional summaries are session-specific.
%
%   - Structural and functional intervals describe
%     interindividual variability (IQR).
%
%   - Behavioral confidence intervals describe
%     corrected-resampled statistical uncertainty.
%
%   - Affinity aggregation requires all eight
%     constituent values for a given participant.
%
%   - Missing participant values are preserved in
%     the individual tables and excluded from the
%     corresponding cohort summaries.
%
%   - No new hypothesis tests or multiple-comparison
%     corrections are performed.
%
%   - Historical numerical values are not used as
%     inputs.
%
% Dependencies
% ------------
%   MATLAB built-in functions.
%
%   Statistics and Machine Learning Toolbox:
%       prctile
%
% See also
% --------
%   Paper3_SummarizeStructureFunction
%   Paper3_StatisticsLayer1
%   Paper3_StatisticsLayer2
%   Paper3_StatisticsLayer3
%   Paper3_StatisticsLayer4
%   Paper3_StatisticsLayer5
%   Paper3_StatisticsLayer6
%   Paper3_StatisticsLayer7



    %% 1. Validate input statistics

    Info = ValidateInputs( ...
        LayerStats,StructureFunctionStats);

    SubjectIndices = Info.SubjectIndices;

    S = Info.NumSubjects;

    SessionNames = {'REST1','REST2'};

    DirectionNames = {'Low','High'};



    %% 2. Define the historical forest inventory

    ConfigurationMetadata = CreateInventory();

    NumConfigurations = height(ConfigurationMetadata);

    IntegratedIndices = find( ...
        ConfigurationMetadata.IsIntegrated);

    NumIntegrated = numel(IntegratedIndices);

    assert(NumConfigurations == 27);

    assert(NumIntegrated == 14);



    %% 3. Resolve structure-function configurations

    SourceIndices = cell(NumConfigurations,1);

    SourceConditionNames = cell(NumConfigurations,1);

    NumSourceConfigurations = zeros( ...
        NumConfigurations,1);

    for c = IntegratedIndices'

        Layer = ConfigurationMetadata.Layer(c);

        SF = StructureFunctionStats{Layer-1};

        SourceIndices{c} = ResolveSource( ...
            SF,ConfigurationMetadata(c,:));

        Names = string(SF.ConditionNames(:));

        SourceConditionNames{c} = ...
            Names(SourceIndices{c});

        NumSourceConfigurations(c) = ...
            numel(SourceIndices{c});
    end

    ConfigurationMetadata.SourceIndices = ...
        SourceIndices;

    ConfigurationMetadata.SourceConditionNames = ...
        SourceConditionNames;

    ConfigurationMetadata.NumSourceConfigurations = ...
        NumSourceConfigurations;



    %% 4. Initialize participant-level outputs

    StructuralValues = nan(S,2,NumIntegrated);

    FunctionalValues = nan(S,2,2,NumIntegrated);

    StructuralSourceCounts = zeros( ...
        S,2,NumIntegrated);

    FunctionalSourceCounts = zeros( ...
        S,2,2,NumIntegrated);



    %% 5. Compute integrated participant distances

    for j = 1:NumIntegrated

        c = IntegratedIndices(j);

        Layer = ConfigurationMetadata.Layer(c);

        SF = StructureFunctionStats{Layer-1};

        Indices = SourceIndices{c};

        DescriptorNames = string( ...
            SF.Scalar.DescriptorNames(:));

        Y = double(SF.Scalar.ParticipantValues);

        NumSources = numel(Indices);


        %% 5.1. Structural distances

        StructuralDescriptors = { ...
            'ProjectorLowAUC', ...
            'ProjectorHighAUC'};

        for d = 1:2

            q = FindUnique( ...
                DescriptorNames == ...
                StructuralDescriptors{d}, ...
                'Structural descriptor');

            Current = reshape( ...
                Y(:,q,Indices),S,NumSources);

            Current = 1-Current;

            [Values,Counts] = AggregateSources(Current);

            StructuralValues(:,d,j) = Values;

            StructuralSourceCounts(:,d,j) = Counts;
        end


        %% 5.2. Functional distances

        for d = 1:2

            for s = 1:2

                Descriptor = sprintf( ...
                    '%s_%s_FCAUC', ...
                    SessionNames{s},DirectionNames{d});

                q = FindUnique( ...
                    DescriptorNames == Descriptor, ...
                    'Functional descriptor');

                Current = reshape( ...
                    Y(:,q,Indices),S,NumSources);

                Current = 1-Current;

                [Values,Counts] = ...
                    AggregateSources(Current);

                FunctionalValues(:,d,s,j) = Values;

                FunctionalSourceCounts(:,d,s,j) = ...
                    Counts;
            end
        end
    end



    %% 6. Construct individual and summary tables

    IndividualStructure = BuildIndividualTable( ...
        ConfigurationMetadata,IntegratedIndices, ...
        SubjectIndices,StructuralValues, ...
        StructuralSourceCounts,false);

    IndividualFunction = BuildIndividualTable( ...
        ConfigurationMetadata,IntegratedIndices, ...
        SubjectIndices,FunctionalValues, ...
        FunctionalSourceCounts,true);

    StructuralSummary = BuildSummaryTable( ...
        IndividualStructure,false);

    FunctionalSummary = BuildSummaryTable( ...
        IndividualFunction,true);



    %% 7. Retrieve historical behavioral contrasts

    ExtendedBehaviorForest = BuildBehaviorTable( ...
        LayerStats,ConfigurationMetadata,Info);



    %% 8. Associate structure-function summaries

    ExtendedBehaviorForest = AttachSummaries( ...
        ExtendedBehaviorForest, ...
        StructuralSummary,FunctionalSummary);

    ForestSummary = ExtendedBehaviorForest( ...
        ExtendedBehaviorForest.IsIntegrated,:);



    %% 9. Assemble coverage information

    Coverage = struct();

    Coverage.Structural = StructuralSummary(:,{ ...
        'ConfigurationIndex','Layer', ...
        'Configuration','Direction', ...
        'NumParticipants','NumValid','NumMissing'});

    Coverage.Functional = FunctionalSummary(:,{ ...
        'ConfigurationIndex','Layer', ...
        'Configuration','Direction','Session', ...
        'NumParticipants','NumValid','NumMissing'});

    Coverage.StructuralSourceCounts = ...
        StructuralSourceCounts;

    Coverage.FunctionalSourceCounts = ...
        FunctionalSourceCounts;

    Coverage.IntegratedIndices = IntegratedIndices;

    Coverage.CompleteSourceAggregation = true;

    Coverage.AllStructuralValuesAvailable = ...
        all(isfinite(StructuralValues(:)));

    Coverage.AllFunctionalValuesAvailable = ...
        all(isfinite(FunctionalValues(:)));



    %% 10. Verify integrated assembly

    Verification = VerifyAssembly( ...
        ConfigurationMetadata, ...
        IndividualStructure,IndividualFunction, ...
        StructuralSummary,FunctionalSummary, ...
        ForestSummary,ExtendedBehaviorForest, ...
        SubjectIndices);



    %% 11. Analysis metadata

    Metadata = struct();

    Metadata.FormatVersion = 1;

    Metadata.TargetName = 'Cognition';

    Metadata.PredictionMetric = 'R2';

    Metadata.NumSubjects = S;

    Metadata.NumLayers = 7;

    Metadata.NumIntegratedConfigurations = ...
        NumIntegrated;

    Metadata.NumExtendedConfigurations = ...
        NumConfigurations;

    Metadata.NumIntegratedSourceConfigurations = ...
        sum(NumSourceConfigurations);

    Metadata.NumIntegratedRows = ...
        height(ForestSummary);

    Metadata.NumExtendedRows = ...
        height(ExtendedBehaviorForest);

    Metadata.NumPrimaryHypotheses = ...
        sum(Info.NumHypotheses);

    Metadata.NumHypothesesByLayer = ...
        Info.NumHypotheses;

    Metadata.NumCorrectionFamilies = 7;

    Metadata.Alpha = Info.Alpha;

    Metadata.MinAbsDeltaAUC = ...
        Info.MinAbsDeltaAUC;

    Metadata.SessionNames = SessionNames;

    Metadata.DirectionNames = DirectionNames;

    Metadata.ConfigurationSelection = ...
        'Historical forest inventory';

    Metadata.RowOrdering = ...
        'Configuration, direction, session';

    Metadata.StructuralMetric = ...
        'One minus normalized projector similarity AUC';

    Metadata.FunctionalMetric = ...
        'One minus normalized FC similarity AUC';

    Metadata.AffinityAggregation = ...
        'Equal-weight mean across eight configurations';

    Metadata.AffinityMissingness = ...
        'All eight constituent values required';

    Metadata.ParticipantWeighting = 'Equal';

    Metadata.CohortMissingness = ...
        'Available finite participant values';

    Metadata.StructureFunctionCenter = 'Mean';

    Metadata.StructureFunctionInterval = ...
        '25th and 75th percentiles';

    Metadata.BehaviorCenter = 'Mean difference';

    Metadata.BehaviorInterval = ...
        'Upstream corrected-resampled confidence interval';

    Metadata.BehaviorConfidenceLevel = ...
        1-Info.Alpha;

    Metadata.MultipleComparisonCorrection = ...
        'Inherited layer-specific Holm correction';

    Metadata.ReportingDecisions = ...
        'Inherited cross-session findings';

    Metadata.InferentialTestsPerformed = false;

    Metadata.HolmCorrectionRecomputed = false;

    Metadata.AggregationPrecision = 'double';

    Metadata.HistoricalNumericalValuesUsed = false;

    Metadata.ActualPartitionIdentityVerified = false;



    %% 12. Assemble output

    Stats = struct();

    Stats.Metadata = Metadata;

    Stats.ConfigurationMetadata = ...
        ConfigurationMetadata;

    Stats.SubjectIndices = SubjectIndices;

    Stats.IndividualStructure = IndividualStructure;

    Stats.IndividualFunction = IndividualFunction;

    Stats.StructuralSummary = StructuralSummary;

    Stats.FunctionalSummary = FunctionalSummary;

    Stats.ForestSummary = ForestSummary;

    Stats.ExtendedBehaviorForest = ...
        ExtendedBehaviorForest;

    Stats.Coverage = Coverage;

    Stats.Verification = Verification;

    Stats.Resampling = Info.Resampling;

    Stats.Notes = { ...
        ['Structural and functional intervals ', ...
        'represent interindividual variability.']; ...
        ['Behavioral intervals represent ', ...
        'corrected-resampled statistical uncertainty.']; ...
        ['Affinity configurations are aggregated ', ...
        'within participants before cohort summaries.']; ...
        ['Missing participant values are retained ', ...
        'in the individual tables.']; ...
        ['No statistical inference is recomputed ', ...
        'during integrated assembly.']; ...
        ['Historical figure selections are preserved ', ...
        'but revised numerical conventions are used.']; ...
        ['Resampling sizes are checked; actual split ', ...
        'membership must be verified upstream.']};
end



function Info = ValidateInputs( ...
    LayerStats,StructureFunctionStats)
% Validate the statistical input structures and
% their common analysis metadata.

    assert(iscell(LayerStats) && ...
        isvector(LayerStats) && ...
        numel(LayerStats) == 7, ...
        'LayerStats must contain seven layer outputs.');

    assert(iscell(StructureFunctionStats) && ...
        isvector(StructureFunctionStats) && ...
        numel(StructureFunctionStats) == 4, ...
        ['StructureFunctionStats must contain ', ...
        'four layer outputs.']);

    ExpectedHypotheses = [28;16;8;20;24;32;48];

    ExpectedSFConfigurations = [4;2;24;6];

    Required = { ...
        'Metadata','SubjectIndices', ...
        'FactorNames','SessionNames','DirectionNames', ...
        'Alpha','MinAbsDeltaAUC','Resampling', ...
        'Tests','CrossSessionFindings'};

    SubjectIndices = [];

    Alpha = [];

    MinAbsDeltaAUC = [];

    Resampling = [];

    NumHypotheses = zeros(7,1);


    %% 1. Validate behavioral statistics

    for Layer = 1:7

        A = LayerStats{Layer};

        assert(isstruct(A) && isscalar(A) && ...
            all(isfield(A,Required)), ...
            'Incomplete behavioral layer statistics.');

        assert(A.Metadata.Layer == Layer, ...
            'Incorrect behavioral layer ordering.');

        assert(A.Metadata.FormatVersion == 1, ...
            'Unsupported behavioral statistics version.');

        IDs = A.SubjectIndices(:);

        validateattributes(IDs,{'numeric'}, ...
            {'real','finite','integer','positive', ...
            'nonempty'});

        assert(numel(unique(IDs)) == numel(IDs), ...
            'Duplicate participant identifiers.');

        Factors = string(A.FactorNames(:));

        assert(numel(Factors) == 4 && ...
            numel(unique(Factors)) == 4 && ...
            nnz(Factors == "Cognition") == 1, ...
            'Invalid behavioral factor metadata.');

        assert(isequal(string(A.SessionNames(:)), ...
            ["REST1";"REST2"]), ...
            'Invalid behavioral session ordering.');

        assert(isequal(string(A.DirectionNames(:)), ...
            ["low";"high"]), ...
            'Invalid behavioral direction ordering.');

        validateattributes(A.Alpha,{'numeric'}, ...
            {'scalar','real','finite','>',0,'<',1});

        validateattributes(A.MinAbsDeltaAUC, ...
            {'numeric'}, ...
            {'scalar','real','finite','nonnegative'});

        assert(isstruct(A.Tests) && ...
            isscalar(A.Tests) && ...
            isfield(A.Tests,'Results'), ...
            'Invalid statistical test output.');

        T = A.Tests.Results;

        F = A.CrossSessionFindings;

        NumHypotheses(Layer) = numel(T);

        assert(numel(T) == ExpectedHypotheses(Layer), ...
            'Unexpected layer hypothesis count.');

        assert(numel(F) == ...
            ExpectedHypotheses(Layer)/2, ...
            'Unexpected cross-session finding count.');

        assert(A.Tests.NumContrasts == numel(T));

        assert(A.Tests.Alpha == A.Alpha);

        assert(strcmpi( ...
            A.Tests.CorrectionMethod,'Holm'));

        assert(isequal( ...
            A.Tests.NumTrain(:), ...
            A.Resampling.NumTrain(:)));

        assert(isequal( ...
            A.Tests.NumTest(:), ...
            A.Resampling.NumTest(:)));

        assert(A.Tests.NumSplits == ...
            A.Resampling.NumSplits);

        assert(all(A.Tests.NumTrain(:)+ ...
            A.Tests.NumTest(:) == numel(IDs)));

        assert(numel(A.Tests.NumTrain) == ...
            A.Tests.NumSplits);

        assert(numel(A.Tests.NumTest) == ...
            A.Tests.NumSplits);

        Keys = string({T.Comparison})'+"|"+ ...
            string({T.Direction})'+"|"+ ...
            string({T.Session})';

        assert(numel(unique(Keys)) == numel(T), ...
            'Duplicate behavioral hypothesis identities.');

        FindingKeys = string({F.Comparison})'+"|"+ ...
            string({F.Direction})';

        assert(numel(unique(FindingKeys)) == ...
            numel(F), ...
            'Duplicate cross-session finding identities.');

        assert(all([F.Alpha] == A.Alpha));

        assert(all([F.MinAbsDeltaAUC] == ...
            A.MinAbsDeltaAUC));

        if Layer == 1

            SubjectIndices = IDs;

            Alpha = A.Alpha;

            MinAbsDeltaAUC = A.MinAbsDeltaAUC;

            Resampling = A.Resampling;

            ReferenceFactors = sort(Factors);

        else

            assert(isequal(IDs,SubjectIndices), ...
                'Behavioral participant ordering differs.');

            assert(isequal(sort(Factors), ...
                ReferenceFactors), ...
                'Behavioral factor identities differ.');

            assert(A.Alpha == Alpha, ...
                'Inconsistent significance thresholds.');

            assert(A.MinAbsDeltaAUC == ...
                MinAbsDeltaAUC, ...
                'Inconsistent magnitude thresholds.');

            assert(A.Resampling.NumSplits == ...
                Resampling.NumSplits, ...
                'Inconsistent resampling counts.');

            assert(isequal( ...
                A.Resampling.NumTrain(:), ...
                Resampling.NumTrain(:)), ...
                'Inconsistent training sizes.');

            assert(isequal( ...
                A.Resampling.NumTest(:), ...
                Resampling.NumTest(:)), ...
                'Inconsistent test sizes.');
        end
    end


    %% 2. Validate structure-function statistics

    S = numel(SubjectIndices);

    RequiredSF = { ...
        'Metadata','SubjectIndices','NumSubjects', ...
        'NumRegions','NumConfigurations', ...
        'ConditionNames','ConfigurationMetadata', ...
        'Scalar','SessionNames','DirectionNames'};

    ExpectedDescriptors = [ ...
        "HungarianMean"; ...
        "ProjectorLowAUC"; ...
        "ProjectorHighAUC"; ...
        "REST1_Low_FCAUC"; ...
        "REST1_High_FCAUC"; ...
        "REST2_Low_FCAUC"; ...
        "REST2_High_FCAUC"];

    for j = 1:4

        A = StructureFunctionStats{j};

        Layer = j+1;

        assert(isstruct(A) && isscalar(A) && ...
            all(isfield(A,RequiredSF)), ...
            'Incomplete structure-function statistics.');

        assert(A.Metadata.Layer == Layer, ...
            'Incorrect structure-function layer ordering.');

        assert(A.Metadata.FormatVersion == 1, ...
            'Unsupported structure-function version.');

        assert(isequal(A.SubjectIndices(:), ...
            SubjectIndices), ...
            'Structure-function participant ordering differs.');

        assert(A.NumSubjects == S);

        assert(A.NumRegions == 216);

        C = ExpectedSFConfigurations(j);

        assert(A.NumConfigurations == C);

        assert(isequal(string(A.SessionNames(:)), ...
            ["REST1";"REST2"]));

        assert(isequal( ...
            lower(string(A.DirectionNames(:))), ...
            ["low";"high"]));

        Names = string(A.ConditionNames(:));

        assert(numel(Names) == C);

        assert(all(~ismissing(Names)) && ...
            all(strlength(strtrim(Names)) > 0));

        assert(numel(unique(Names)) == C, ...
            'Duplicate structure-function conditions.');

        T = A.ConfigurationMetadata;

        assert(istable(T) && height(T) == C);

        assert(isequal( ...
            string(T.ConditionName(:)),Names), ...
            'Condition metadata and array order differ.');

        assert(all(T.Layer == Layer));

        assert(isstruct(A.Scalar) && ...
            isscalar(A.Scalar));

        Descriptors = string( ...
            A.Scalar.DescriptorNames(:));

        assert(isequal(sort(Descriptors), ...
            sort(ExpectedDescriptors)), ...
            'Invalid scalar descriptor inventory.');

        Y = A.Scalar.ParticipantValues;

        validateattributes(Y,{'single','double'}, ...
            {'real','nonsparse'});

        assert(isequal(size(Y),[S,7,C]), ...
            'Invalid participant scalar dimensions.');

        assert(~any(isinf(Y(:))), ...
            'Infinite participant similarity values.');

        % Projector similarities lie in [0,1].
        % FC correlations lie in [-1,1].
        % Small numerical boundary deviations are
        % tolerated but never clipped.

        Tol = 1e-6;

        for q = 1:numel(Descriptors)

            Current = double(Y(:,q,:));

            Current = Current(isfinite(Current));

            if contains(Descriptors(q),"FCAUC")

                Lower = -1;

            else

                Lower = 0;
            end

            assert(all(Current >= Lower-Tol) && ...
                all(Current <= 1+Tol), ...
                'Participant similarity outside valid range.');
        end

        assert(A.Metadata.RetainTerminalHighFC, ...
            'Inconsistent terminal high-pass FC convention.');
    end


    %% 3. Return common metadata

    Info = struct();

    Info.SubjectIndices = SubjectIndices;

    Info.NumSubjects = S;

    Info.Alpha = Alpha;

    Info.MinAbsDeltaAUC = MinAbsDeltaAUC;

    Info.Resampling = Resampling;

    Info.NumHypotheses = NumHypotheses;
end



function T = CreateInventory()
% Define the exact historical forest selection.
%
% Comparison identifies the revised behavioral
% contrast. SourceKey identifies the corresponding
% structure-function configuration or kernel.

    Layer = [ ...
        repmat(1,5,1); ...
        repmat(2,4,1); ...
        repmat(3,2,1); ...
        repmat(4,3,1); ...
        repmat(5,5,1); ...
        repmat(6,4,1); ...
        repmat(7,4,1)];

    Configuration = [ ...
        "Scale 2 to 3"; ...
        "Scale 3 to 4"; ...
        "Subcortex (Scale 2)"; ...
        "Subcortex (Scale 3)"; ...
        "Subcortex (Scale 4)"; ...
        "Fiber count"; ...
        "Median length"; ...
        "Median FA"; ...
        "Median ADC"; ...
        "Population average"; ...
        "Population consensus"; ...
        "Cosine"; ...
        "Gaussian"; ...
        "Spearman"; ...
        "Unnormalized Laplacian"; ...
        "Adjacency"; ...
        "Modularity"; ...
        "Diffusion alpha=0.5"; ...
        "Diffusion alpha=1"; ...
        "Heat - index matched"; ...
        "Heat - power matched"; ...
        "Regularized - index matched"; ...
        "Regularized - power matched"; ...
        "Covariance - off-diagonal"; ...
        "Covariance - full"; ...
        "Energy - Pearson"; ...
        "Energy - cosine"];

    Comparison = [ ...
        "Cortex_Scale3_minus_Scale2"; ...
        "Cortex_Scale4_minus_Scale3"; ...
        "SubcortexEffect_Scale2"; ...
        "SubcortexEffect_Scale3"; ...
        "SubcortexEffect_Scale4"; ...
        "FC_minus_NFD"; ...
        "ML_minus_NFD"; ...
        "MFA_minus_NFD"; ...
        "MADC_minus_NFD"; ...
        "POP_ALL_minus_IND"; ...
        "POP_CONS_minus_IND"; ...
        "Cosine_minus_Raw"; ...
        "Gaussian_minus_Raw"; ...
        "Spearman_minus_Raw"; ...
        "UnnormL_minus_NormL"; ...
        "Adj_minus_NormL"; ...
        "Mod_minus_NormL"; ...
        "Diff05_minus_NormL"; ...
        "Diff1_minus_NormL"; ...
        "Heat_Indices_minus_Rectangular_NFD"; ...
        "Heat_Power_minus_Rectangular_NFD"; ...
        "Regularized_Indices_minus_Rectangular_NFD"; ...
        "Regularized_Power_minus_Rectangular_NFD"; ...
        "Cov_off_minus_FC"; ...
        "Cov_full_minus_FC"; ...
        "Energy_Pearson_minus_FC"; ...
        "Energy_Cosine_minus_FC"];

    SourceKey = [ ...
        repmat("",5,1); ...
        "FiberCount"; ...
        "MedianLength"; ...
        "MedianFA"; ...
        "MedianADC"; ...
        "AllEdges_AllValues"; ...
        "ConsensusEdges_AllValues"; ...
        "cosine"; ...
        "gaussian"; ...
        "spearman"; ...
        "Laplacian"; ...
        "Adjacency"; ...
        "Modularity"; ...
        "Diffusion_05"; ...
        "Diffusion_1"; ...
        repmat("",8,1)];

    SourceConfiguration = [ ...
        "AdjacentCortexScale:2:3"; ...
        "AdjacentCortexScale:3:4"; ...
        "SubcortexEffect:2:2"; ...
        "SubcortexEffect:3:3"; ...
        "SubcortexEffect:4:4"; ...
        "FiberCount"; ...
        "MedianLength"; ...
        "MedianFA"; ...
        "MedianADC"; ...
        "Population AllEdges"; ...
        "Population Consensus"; ...
        "Cosine"; ...
        "Gaussian"; ...
        "Spearman"; ...
        "Unnormalized Laplacian"; ...
        "Adjacency"; ...
        "Modularity"; ...
        "Diffusion 0.5"; ...
        "Diffusion 1"; ...
        "Heat Indices vs Rectangular"; ...
        "Heat Power vs Rectangular"; ...
        "Regularized Indices vs Rectangular"; ...
        "Regularized Power vs Rectangular"; ...
        "Cov_off"; ...
        "Cov_full"; ...
        "Energy_Pearson"; ...
        "Energy_Cosine"];

    ConfigurationIndex = (1:27)';

    IsIntegrated = Layer >= 2 & Layer <= 5;

    Aggregation = repmat("Not evaluated",27,1);

    Aggregation(IsIntegrated) = ...
        "Single configuration";

    Aggregation(Layer == 4) = ...
        "Mean across 8 configurations";

    T = table( ...
        ConfigurationIndex,Layer,Configuration, ...
        Comparison,SourceKey,SourceConfiguration, ...
        IsIntegrated,Aggregation);
end



function Indices = ResolveSource(SF,Row)
% Resolve structure-function configurations by
% methodological identity rather than array order.

    Names = string(SF.ConditionNames(:));

    T = SF.ConfigurationMetadata;

    Layer = Row.Layer;

    Key = Row.SourceKey;

    if Layer == 4

        % Each kernel must contain exactly one
        % configuration for every density and
        % sparsification combination.

        Methods = ["knn","mst"];

        Densities = [0.1,0.2,0.3,0.4];

        KernelMask = strcmpi(T.AffinityKernel,Key);

        assert(nnz(KernelMask) == 8, ...
            'Affinity kernel must have eight configurations.');

        Indices = zeros(8,1);

        k = 0;

        for m = 1:2

            for q = 1:4

                k = k+1;

                Match = KernelMask & ...
                    strcmpi(T.Sparsification,Methods(m)) & ...
                    abs(T.TargetDensity-Densities(q)) ...
                    <= 1e-12;

                Indices(k) = FindUnique( ...
                    Match,'Affinity configuration');
            end
        end

        assert(numel(unique(Indices)) == 8);

    else

        Indices = FindUnique( ...
            Names == Key, ...
            'Structure-function configuration');


        %% Verify the underlying methodological identity

        switch Layer

            case 2

                ExpectedNames = [ ...
                    "FiberCount"; ...
                    "MedianLength"; ...
                    "MedianFA"; ...
                    "MedianADC"];

                ExpectedProperties = [1;5;6;7];

                q = FindUnique( ...
                    ExpectedNames == Key, ...
                    'Structural property');

                assert(T.PropertyIndex(Indices) == ...
                    ExpectedProperties(q));

            case 3

                if Key == "AllEdges_AllValues"

                    ExpectedMethod = 1;

                else

                    ExpectedMethod = 3;
                end

                assert(T.PopulationMethod(Indices) == ...
                    ExpectedMethod);

            case 5

                switch Key

                    case "Laplacian"

                        ExpectedOperator = "laplacian";

                    case "Adjacency"

                        ExpectedOperator = "adjacency";

                    case "Modularity"

                        ExpectedOperator = "modularity";

                    otherwise

                        ExpectedOperator = "diffusion";
                end

                assert(strcmpi( ...
                    T.GraphOperator(Indices), ...
                    ExpectedOperator));

                if Key == "Diffusion_05"

                    assert(T.Alpha(Indices) == 0.5);

                elseif Key == "Diffusion_1"

                    assert(T.Alpha(Indices) == 1);
                end

            otherwise

                error('Unsupported integrated layer.');
        end
    end
end



function [Values,Counts] = AggregateSources(Y)
% Aggregate constituent configurations within
% participants, requiring complete source coverage.

    NumSources = size(Y,2);

    Counts = sum(isfinite(Y),2);

    Complete = Counts == NumSources;

    Values = nan(size(Y,1),1);

    Values(Complete) = mean(Y(Complete,:),2);
end



function T = BuildIndividualTable( ...
    Inventory,IntegratedIndices,SubjectIndices, ...
    Values,SourceCounts,IsFunctional)
% Assemble participant-level distances while
% preserving missing values and source coverage.

    S = numel(SubjectIndices);

    C = numel(IntegratedIndices);

    NumSessions = 1+double(IsFunctional);

    NumRows = S*C*2*NumSessions;

    ConfigurationIndex = zeros(NumRows,1);

    Layer = zeros(NumRows,1);

    Configuration = strings(NumRows,1);

    Direction = strings(NumRows,1);

    Session = strings(NumRows,1);

    ParticipantIndex = zeros(NumRows,1);

    SubjectIndex = zeros(NumRows,1, ...
        'like',SubjectIndices);

    IntegratedDistance = nan(NumRows,1);

    NumSourceConfigurations = zeros(NumRows,1);

    NumValidSources = zeros(NumRows,1);

    Directions = ["Low","High"];

    Sessions = ["REST1","REST2"];

    Row = 0;

    for j = 1:C

        c = IntegratedIndices(j);

        for d = 1:2

            for s = 1:NumSessions

                Rows = Row+(1:S);

                ConfigurationIndex(Rows) = c;

                Layer(Rows) = Inventory.Layer(c);

                Configuration(Rows) = ...
                    Inventory.Configuration(c);

                Direction(Rows) = Directions(d);

                ParticipantIndex(Rows) = (1:S)';

                SubjectIndex(Rows) = SubjectIndices;

                NumSourceConfigurations(Rows) = ...
                    Inventory.NumSourceConfigurations(c);

                if IsFunctional

                    Session(Rows) = Sessions(s);

                    IntegratedDistance(Rows) = ...
                        Values(:,d,s,j);

                    NumValidSources(Rows) = ...
                        SourceCounts(:,d,s,j);

                else

                    IntegratedDistance(Rows) = ...
                        Values(:,d,j);

                    NumValidSources(Rows) = ...
                        SourceCounts(:,d,j);
                end

                Row = Row+S;
            end
        end
    end

    IsValid = isfinite(IntegratedDistance);

    assert(isequal(IsValid, ...
        NumValidSources == NumSourceConfigurations));

    T = table( ...
        ConfigurationIndex,Layer,Configuration, ...
        Direction,Session,ParticipantIndex, ...
        SubjectIndex,IntegratedDistance, ...
        NumSourceConfigurations,NumValidSources, ...
        IsValid);

    if ~IsFunctional

        T = removevars(T,'Session');
    end
end



function T = BuildSummaryTable(Individual,IsFunctional)
% Compute descriptive cohort statistics after
% participant-level configuration aggregation.

    Keys = { ...
        'ConfigurationIndex','Layer', ...
        'Configuration','Direction'};

    if IsFunctional

        Keys{end+1} = 'Session';
    end

    T = unique(Individual(:,Keys),'rows','stable');

    N = height(T);

    Mean = nan(N,1);

    Q25 = nan(N,1);

    Median = nan(N,1);

    Q75 = nan(N,1);

    NumParticipants = zeros(N,1);

    NumValid = zeros(N,1);

    NumMissing = zeros(N,1);

    NumSourceConfigurations = zeros(N,1);

    for r = 1:N

        Match = Individual.ConfigurationIndex == ...
            T.ConfigurationIndex(r) & ...
            Individual.Direction == T.Direction(r);

        if IsFunctional

            Match = Match & ...
                Individual.Session == T.Session(r);
        end

        Current = Individual(Match,:);

        assert(numel(unique(Current.SubjectIndex)) == ...
            height(Current), ...
            'Duplicate participants within summary.');

        NumParticipants(r) = height(Current);

        NumSourceConfigurations(r) = ...
            Current.NumSourceConfigurations(1);

        assert(all(Current.NumSourceConfigurations == ...
            NumSourceConfigurations(r)));

        Y = Current.IntegratedDistance;

        Y = Y(isfinite(Y));

        NumValid(r) = numel(Y);

        NumMissing(r) = ...
            NumParticipants(r)-NumValid(r);

        if ~isempty(Y)

            Mean(r) = mean(Y);

            Q = prctile(Y,[25,50,75]);

            Q25(r) = Q(1);

            Median(r) = Q(2);

            Q75(r) = Q(3);
        end
    end

    T.Mean = Mean;

    T.Q25 = Q25;

    T.Median = Median;

    T.Q75 = Q75;

    T.NumParticipants = NumParticipants;

    T.NumValid = NumValid;

    T.NumMissing = NumMissing;

    T.NumSourceConfigurations = ...
        NumSourceConfigurations;
end



function T = BuildBehaviorTable( ...
    LayerStats,Inventory,Info)
% Retrieve the historical behavioral contrasts
% without recomputing inference.

    C = height(Inventory);

    NumRows = C*4;

    ConfigurationIndex = zeros(NumRows,1);

    Layer = zeros(NumRows,1);

    Configuration = strings(NumRows,1);

    Comparison = strings(NumRows,1);

    Direction = strings(NumRows,1);

    Session = strings(NumRows,1);

    DeltaAUC = nan(NumRows,1);

    DeltaAUC_CI_Lower = nan(NumRows,1);

    DeltaAUC_CI_Upper = nan(NumRows,1);

    p = nan(NumRows,1);

    pHolm = nan(NumRows,1);

    SignificantHolm = false(NumRows,1);

    Replicated = false(NumRows,1);

    BothLargeEnough = false(NumRows,1);

    RetainInMainText = false(NumRows,1);

    IsIntegrated = false(NumRows,1);

    SourceConfiguration = strings(NumRows,1);

    StructureAggregation = strings(NumRows,1);

    FunctionAggregation = strings(NumRows,1);

    SourceTestIndex = zeros(NumRows,1);

    SourceFindingIndex = zeros(NumRows,1);

    SourceTestName = strings(NumRows,1);

    NumFamilyHypotheses = zeros(NumRows,1);

    Alpha = repmat(Info.Alpha,NumRows,1);

    MinAbsDeltaAUC = repmat( ...
        Info.MinAbsDeltaAUC,NumRows,1);

    Directions = ["Low","High"];

    Sessions = ["REST1","REST2"];

    Row = 0;

    for c = 1:C

        L = Inventory.Layer(c);

        A = LayerStats{L};

        Tests = A.Tests.Results;

        Findings = A.CrossSessionFindings;

        TestComparisons = string({Tests.Comparison})';

        TestDirections = string({Tests.Direction})';

        TestSessions = string({Tests.Session})';

        FindingComparisons = ...
            string({Findings.Comparison})';

        FindingDirections = ...
            string({Findings.Direction})';

        Key = Inventory.Comparison(c);

        for d = 1:2

            DirectionKey = lower(Directions(d));

            f = FindUnique( ...
                FindingComparisons == Key & ...
                FindingDirections == DirectionKey, ...
                'Cross-session finding');

            F = Findings(f);

            for s = 1:2

                Row = Row+1;

                SessionKey = Sessions(s);

                h = FindUnique( ...
                    TestComparisons == Key & ...
                    TestDirections == DirectionKey & ...
                    TestSessions == SessionKey, ...
                    'Behavioral hypothesis');

                R = Tests(h);

                B = R.Statistics;

                validateattributes(B.MeanDifference, ...
                    {'numeric'}, ...
                    {'scalar','real','finite'});

                validateattributes(B.CI,{'numeric'}, ...
                    {'vector','numel',2,'real','finite'});

                validateattributes(R.P,{'numeric'}, ...
                    {'scalar','real','finite','>=',0,'<=',1});

                validateattributes(R.PHolm,{'numeric'}, ...
                    {'scalar','real','finite','>=',0,'<=',1});

                assert(B.CI(1) <= B.MeanDifference && ...
                    B.CI(2) >= B.MeanDifference, ...
                    'Invalid behavioral confidence interval.');

                assert(R.PHolm >= R.P-1e-12);

                assert(R.Significant == ...
                    (R.PHolm < Info.Alpha));

                assert(B.Alpha == Info.Alpha);

                assert(B.P == R.P);

                assert(B.NumSplits == ...
                    Info.Resampling.NumSplits);

                assert(abs(B.Correction- ...
                    Info.Resampling.Correction) <= 1e-12);

                VerifyFinding(F,R,SessionKey,Info);

                ConfigurationIndex(Row) = c;

                Layer(Row) = L;

                Configuration(Row) = ...
                    Inventory.Configuration(c);

                Comparison(Row) = Key;

                Direction(Row) = Directions(d);

                Session(Row) = SessionKey;

                DeltaAUC(Row) = B.MeanDifference;

                DeltaAUC_CI_Lower(Row) = B.CI(1);

                DeltaAUC_CI_Upper(Row) = B.CI(2);

                p(Row) = R.P;

                pHolm(Row) = R.PHolm;

                SignificantHolm(Row) = R.Significant;

                Replicated(Row) = F.Replicated;

                BothLargeEnough(Row) = F.BothLargeEnough;

                RetainInMainText(Row) = ...
                    F.RetainInMainText;

                IsIntegrated(Row) = ...
                    Inventory.IsIntegrated(c);

                SourceConfiguration(Row) = ...
                    Inventory.SourceConfiguration(c);

                StructureAggregation(Row) = ...
                    Inventory.Aggregation(c);

                FunctionAggregation(Row) = ...
                    Inventory.Aggregation(c);

                SourceTestIndex(Row) = h;

                SourceFindingIndex(Row) = f;

                SourceTestName(Row) = string(R.Name);

                NumFamilyHypotheses(Row) = numel(Tests);
            end
        end
    end

    assert(Row == NumRows);

    T = table( ...
        ConfigurationIndex,Layer,Configuration, ...
        Comparison,Direction,Session, ...
        DeltaAUC,DeltaAUC_CI_Lower,DeltaAUC_CI_Upper, ...
        p,pHolm,SignificantHolm,Replicated, ...
        BothLargeEnough,RetainInMainText, ...
        IsIntegrated,SourceConfiguration, ...
        StructureAggregation,FunctionAggregation, ...
        SourceTestIndex,SourceFindingIndex, ...
        SourceTestName,NumFamilyHypotheses, ...
        Alpha,MinAbsDeltaAUC);
end



function VerifyFinding(F,R,Session,Info)
% Verify that inherited cross-session findings
% correspond to the selected statistical result.
%
% These checks do not recompute statistical tests
% or modify any upstream decisions.

    Suffix = char(Session);

    NameField = ['Name_',Suffix];

    DeltaField = ['DeltaAUC_',Suffix];

    PField = ['P_',Suffix];

    PHolmField = ['PHolm_',Suffix];

    SignificantField = ['Significant_',Suffix];

    MagnitudeField = ['LargeEnough_',Suffix];

    assert(strcmp(F.(NameField),R.Name), ...
        'Cross-session finding name mismatch.');

    assert(F.(DeltaField) == ...
        R.Statistics.MeanDifference, ...
        'Cross-session finding effect mismatch.');

    assert(F.(PField) == R.P, ...
        'Cross-session finding p-value mismatch.');

    assert(F.(PHolmField) == R.PHolm, ...
        'Cross-session finding Holm p-value mismatch.');

    assert(F.(SignificantField) == R.Significant, ...
        'Cross-session significance mismatch.');

    assert(F.(MagnitudeField) == ...
        (abs(R.Statistics.MeanDifference) >= ...
        Info.MinAbsDeltaAUC));

    assert(F.BothSignificant == ...
        (F.Significant_REST1 && F.Significant_REST2));

    ExpectedSameDirection = ...
        sign(F.DeltaAUC_REST1) == ...
        sign(F.DeltaAUC_REST2) && ...
        F.DeltaAUC_REST1 ~= 0 && ...
        F.DeltaAUC_REST2 ~= 0;

    assert(F.SameDirection == ExpectedSameDirection);

    assert(F.BothLargeEnough == ...
        (F.LargeEnough_REST1 && F.LargeEnough_REST2));

    assert(F.Replicated == ...
        (F.BothSignificant && F.SameDirection));

    assert(F.RetainInMainText == ...
        (F.Replicated && F.BothLargeEnough));
end



function T = AttachSummaries(T,Structural,Functional)
% Associate participant-level descriptive summaries
% with the corresponding behavioral forest rows.

    N = height(T);

    StructuralIntegratedDistance = nan(N,1);

    StructuralQ25 = nan(N,1);

    StructuralMedian = nan(N,1);

    StructuralQ75 = nan(N,1);

    StructuralNumValid = nan(N,1);

    StructuralNumMissing = nan(N,1);

    FunctionalIntegratedDistance = nan(N,1);

    FunctionalQ25 = nan(N,1);

    FunctionalMedian = nan(N,1);

    FunctionalQ75 = nan(N,1);

    FunctionalNumValid = nan(N,1);

    FunctionalNumMissing = nan(N,1);

    for r = 1:N

        if ~T.IsIntegrated(r)

            continue;
        end

        c = T.ConfigurationIndex(r);

        d = T.Direction(r);

        s = T.Session(r);

        i = FindUnique( ...
            Structural.ConfigurationIndex == c & ...
            Structural.Direction == d, ...
            'Structural summary');

        j = FindUnique( ...
            Functional.ConfigurationIndex == c & ...
            Functional.Direction == d & ...
            Functional.Session == s, ...
            'Functional summary');

        StructuralIntegratedDistance(r) = ...
            Structural.Mean(i);

        StructuralQ25(r) = Structural.Q25(i);

        StructuralMedian(r) = Structural.Median(i);

        StructuralQ75(r) = Structural.Q75(i);

        StructuralNumValid(r) = Structural.NumValid(i);

        StructuralNumMissing(r) = ...
            Structural.NumMissing(i);

        FunctionalIntegratedDistance(r) = ...
            Functional.Mean(j);

        FunctionalQ25(r) = Functional.Q25(j);

        FunctionalMedian(r) = Functional.Median(j);

        FunctionalQ75(r) = Functional.Q75(j);

        FunctionalNumValid(r) = Functional.NumValid(j);

        FunctionalNumMissing(r) = ...
            Functional.NumMissing(j);
    end

    T.StructuralIntegratedDistance = ...
        StructuralIntegratedDistance;

    T.StructuralQ25 = StructuralQ25;

    T.StructuralMedian = StructuralMedian;

    T.StructuralQ75 = StructuralQ75;

    T.StructuralNumValid = StructuralNumValid;

    T.StructuralNumMissing = StructuralNumMissing;

    T.FunctionalIntegratedDistance = ...
        FunctionalIntegratedDistance;

    T.FunctionalQ25 = FunctionalQ25;

    T.FunctionalMedian = FunctionalMedian;

    T.FunctionalQ75 = FunctionalQ75;

    T.FunctionalNumValid = FunctionalNumValid;

    T.FunctionalNumMissing = FunctionalNumMissing;
end



function Verification = VerifyAssembly( ...
    Inventory,IndividualStructure,IndividualFunction, ...
    StructuralSummary,FunctionalSummary, ...
    Forest,Extended,SubjectIndices)
% Verify row counts, participant identities,
% summary agreement and forest consistency.

    Tol = 1e-9;

    S = numel(SubjectIndices);

    assert(height(Inventory) == 27);

    assert(nnz(Inventory.IsIntegrated) == 14);

    assert(sum(Inventory.NumSourceConfigurations) == 35);

    assert(height(IndividualStructure) == 28*S);

    assert(height(IndividualFunction) == 56*S);

    assert(height(StructuralSummary) == 28);

    assert(height(FunctionalSummary) == 56);

    assert(height(Forest) == 56);

    assert(height(Extended) == 108);

    assert(isequaln(Forest, ...
        Extended(Extended.IsIntegrated,:)));

    MaxStructuralMeanError = 0;

    MaxFunctionalMeanError = 0;

    NumParticipantGroupsVerified = 0;


    %% 1. Structural summary verification

    for r = 1:height(StructuralSummary)

        A = StructuralSummary(r,:);

        Match = ...
            IndividualStructure.ConfigurationIndex == ...
            A.ConfigurationIndex & ...
            IndividualStructure.Direction == A.Direction;

        B = IndividualStructure(Match,:);

        assert(height(B) == S);

        assert(isequal(B.SubjectIndex(:), ...
            SubjectIndices(:)));

        Error = VerifyParticipantSummary(B,A,Tol);

        MaxStructuralMeanError = max( ...
            MaxStructuralMeanError,Error);

        NumParticipantGroupsVerified = ...
            NumParticipantGroupsVerified+1;
    end


    %% 2. Functional summary verification

    for r = 1:height(FunctionalSummary)

        A = FunctionalSummary(r,:);

        Match = ...
            IndividualFunction.ConfigurationIndex == ...
            A.ConfigurationIndex & ...
            IndividualFunction.Direction == A.Direction & ...
            IndividualFunction.Session == A.Session;

        B = IndividualFunction(Match,:);

        assert(height(B) == S);

        assert(isequal(B.SubjectIndex(:), ...
            SubjectIndices(:)));

        Error = VerifyParticipantSummary(B,A,Tol);

        MaxFunctionalMeanError = max( ...
            MaxFunctionalMeanError,Error);

        NumParticipantGroupsVerified = ...
            NumParticipantGroupsVerified+1;
    end


    %% 3. Verify session-independent structure

    StructuralFields = { ...
        'StructuralIntegratedDistance', ...
        'StructuralQ25','StructuralMedian', ...
        'StructuralQ75','StructuralNumValid', ...
        'StructuralNumMissing'};

    for r = 1:height(StructuralSummary)

        A = StructuralSummary(r,:);

        Match = Forest.ConfigurationIndex == ...
            A.ConfigurationIndex & ...
            Forest.Direction == A.Direction;

        B = Forest(Match,:);

        assert(height(B) == 2);

        assert(isequal(B.Session,["REST1";"REST2"]));

        assert(isequaln( ...
            B(1,StructuralFields), ...
            B(2,StructuralFields)));

        assert(isequaln( ...
            B.StructuralIntegratedDistance, ...
            repmat(A.Mean,2,1)));

        assert(isequaln( ...
            B.StructuralQ25,repmat(A.Q25,2,1)));

        assert(isequaln( ...
            B.StructuralQ75,repmat(A.Q75,2,1)));
    end


    %% 4. Verify session-specific function

    for r = 1:height(FunctionalSummary)

        A = FunctionalSummary(r,:);

        i = FindUnique( ...
            Forest.ConfigurationIndex == ...
            A.ConfigurationIndex & ...
            Forest.Direction == A.Direction & ...
            Forest.Session == A.Session, ...
            'Functional forest row');

        assert(isequaln( ...
            Forest.FunctionalIntegratedDistance(i), ...
            A.Mean));

        assert(isequaln( ...
            Forest.FunctionalQ25(i),A.Q25));

        assert(isequaln( ...
            Forest.FunctionalQ75(i),A.Q75));
    end


    %% 5. Verify non-evaluated quantities

    NotEvaluated = ~Extended.IsIntegrated;

    StructuralFunctionFields = [ ...
        StructuralFields,{ ...
        'FunctionalIntegratedDistance', ...
        'FunctionalQ25','FunctionalMedian', ...
        'FunctionalQ75','FunctionalNumValid', ...
        'FunctionalNumMissing'}];

    Y = Extended{NotEvaluated, ...
        StructuralFunctionFields};

    assert(all(isnan(Y(:))));


    %% 6. Verify unique behavioral identities

    Keys = string(Extended.Layer)+"|"+ ...
        Extended.Comparison+"|"+ ...
        Extended.Direction+"|"+ ...
        Extended.Session;

    assert(numel(unique(Keys)) == height(Extended));

    assert(all(Extended.pHolm >= Extended.p-Tol));


    %% 7. Return verification diagnostics

    Verification = struct();

    Verification.Passed = true;

    Verification.Tolerance = Tol;

    Verification.NumParticipantGroupsVerified = ...
        NumParticipantGroupsVerified;

    Verification.NumBehavioralRowsVerified = ...
        height(Extended);

    Verification.MaxStructuralMeanError = ...
        MaxStructuralMeanError;

    Verification.MaxFunctionalMeanError = ...
        MaxFunctionalMeanError;

    Verification.ParticipantIdentityVerified = true;

    Verification.HistoricalInventoryVerified = true;

    Verification.StructuralSessionIndependence = true;

    Verification.FunctionalSessionMatching = true;

    Verification.IntegratedExtendedAgreement = true;

    Verification.BehavioralInferenceInherited = true;

    Verification.ActualPartitionIdentityVerified = false;
end



function Error = VerifyParticipantSummary( ...
    Individual,Summary,Tol)
% Independently verify the mean, quartiles and
% coverage of a participant-level summary.

    Y = Individual.IntegratedDistance;

    Valid = isfinite(Y);

    N = nnz(Valid);

    assert(Summary.NumParticipants == numel(Y));

    assert(Summary.NumValid == N);

    assert(Summary.NumMissing == numel(Y)-N);

    assert(isequal(Individual.IsValid,Valid));

    if N == 0

        assert(all(isnan([ ...
            Summary.Mean,Summary.Q25, ...
            Summary.Median,Summary.Q75])));

        Error = 0;

        return;
    end

    Y = Y(Valid);

    ExpectedMean = sum(Y)/N;

    Error = abs(ExpectedMean-Summary.Mean);

    assert(Error <= Tol, ...
        'Participant mean and summary disagree.');

    ExpectedQuartiles = prctile(Y,[25,50,75]);

    ActualQuartiles = [ ...
        Summary.Q25,Summary.Median,Summary.Q75];

    assert(all(abs(ExpectedQuartiles- ...
        ActualQuartiles) <= Tol), ...
        'Participant quartiles and summary disagree.');

    assert(Summary.Q25 <= Summary.Median && ...
        Summary.Median <= Summary.Q75);
end



function Index = FindUnique(Match,Description)
% Require exactly one matching methodological or
% statistical identity.

    Index = find(Match);

    assert(numel(Index) == 1, ...
        '%s: expected one match, found %d.', ...
        Description,numel(Index));
end