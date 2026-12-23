function Stats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives, ...
    Alpha,MinAbsDeltaAUC)
% Paper3_StatisticsLayer4
%
% Compute behavioral prediction statistics for
% Layer 4: affinity graph construction.
%
% SYNTAX
%
%   Stats = Paper3_StatisticsLayer4( ...
%       ReferenceArchive,AffinityArchives)
%
%   Stats = Paper3_StatisticsLayer4( ...
%       ReferenceArchive,AffinityArchives, ...
%       Alpha,MinAbsDeltaAUC)
%
% DESCRIPTION
%
%   Computes descriptive and inferential statistics
%   for the complete Layer 4 factorial design:
%
%       3 affinity kernels
%       2 sparsification approaches
%       4 target density levels
%
%   The 24 affinity configurations are compared
%   with the original normalized fiber density
%   structural connectome.
%
%   Five planned factorial contrasts are evaluated:
%
%       1. Cosine mean minus Raw
%       2. Gaussian mean minus Raw
%       3. Spearman mean minus Raw
%       4. KNN mean minus MST mean
%       5. Linear density trend
%
%   Normalized AUC values are computed before
%   factorial aggregation, preserving the
%   historical computational convention.
%
%   Primary statistical inference concerns
%   Cognition only, with Holm correction across
%   the complete family of 20 hypotheses.
%
% INPUTS
%
%   ReferenceArchive
%       Scalar structure containing the loaded
%       normalized fiber density prediction archive
%       from Layer 2.
%
%       Required archive fields:
%
%           Results
%           PredOpts
%           Cfg
%
%   AffinityArchives
%       Cell vector containing the 24 loaded
%       affinity prediction archives.
%
%       Each archive must contain:
%
%           Results
%           PredOpts
%           Cfg
%
%       Configuration identity is determined
%       from the following Results fields:
%
%           PropertyIndex
%           AffinityKernel
%           Sparsification
%           TargetDensity
%           AffinityParameter
%
%       The input archive ordering is arbitrary.
%
%   Alpha
%       Significance level.
%
%       Default: 0.05.
%
%   MinAbsDeltaAUC
%       Minimum absolute effect magnitude required
%       in both sessions for main-text retention.
%
%       Default: 0.01.
%
% OUTPUTS
%
%   Stats
%       Scalar structure containing configuration
%       metadata, normalized AUC values, mean
%       prediction curves, factorial marginal
%       effects, statistical tests, cross-session
%       findings and behavioral summary tables.
%
%       Main numerical dimensions:
%
%       AUC
%           Split x Factor x Session x Direction
%           x Configuration
%
%       MeanAUC
%           Factor x Session x Direction
%           x Configuration
%
%       MeanCurves
%           Cutoff x Factor x Session x Direction
%           x Configuration
%
%       FactorialAUC
%           Split x Factor x Session x Direction
%           x Kernel x Method x Density
%
%       KernelMeanAUC
%           Split x Factor x Session x Direction
%           x Kernel
%
%       MethodMeanAUC
%           Split x Factor x Session x Direction
%           x Method
%
%       DensityMeanAUC
%           Split x Factor x Session x Direction
%           x Density
%
%       ContrastDifferences
%           Split x Factor x Session x Direction
%           x Contrast
%
%       CurveSpearman
%       CurvePearson
%       CurveMAD
%       CurveBias
%           Factor x Direction x Configuration
%
%       RankingRho
%           Factor x Direction
%
%       ContrastEffectREST1
%       ContrastEffectREST2
%       ContrastSameSign
%           Factor x Direction x Contrast
%
%       Tests
%           Complete primary inferential family.
%
%       CrossSessionFindings
%           Ten matched cross-session comparisons.
%
%       Summary
%           Historical behavioral summary tables:
%
%               BehaviorCognition
%               BehaviorProcessingSpeed
%               CrossSession
%
% NOTES
%
%   - The reference configuration is the original
%     normalized fiber density connectome.
%
%   - All configurations must use Lausanne 2018
%     Scale 3, restricted to 216 cortical regions.
%
%   - The exact historical spectral grid is used:
%
%         K = [5:2:215,216]
%
%   - Integration uses actual spectral fractions,
%     K/216, including the final nonuniform step.
%
%   - Prediction values are converted to double
%     precision before integration and averaging.
%
%   - Factorial aggregation follows the historical
%     multidimensional mean expressions.
%
%   - The density slope expresses the change in
%     normalized AUC per ten percentage points
%     of target graph density.
%
%   - The minimum effect magnitude criterion also
%     applies to this density slope.
%
%   - All primary hypotheses enter one Holm
%     correction family.
%
%   - Cross-session replication requires
%     significance and the same nonzero effect
%     direction in both sessions.
%
%   - Main-text retention additionally requires
%     the minimum absolute effect magnitude in
%     both sessions.
%
%   - Confidence intervals are unadjusted.
%
%   - REST1 and REST2 are repeated acquisitions
%     from the same participant cohort.
%
%   - Structure-function similarity summaries
%     are computed separately.
%
% DEPENDENCIES
%
%   Paper3_ValidateStatisticalInputs
%   GSPTB_ComputeNormalizedAUC
%   Paper3_ComputeCurveConsistency
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%
% SEE ALSO
%
%   Paper3_StatisticsLayer2,
%   Paper3_StatisticsLayer3,
%   Script_Layer4.



    %% 1. Validate top-level inputs
    
    narginchk(2,4);
    
    if nargin < 3 || isempty(Alpha)
    
        Alpha = 0.05;
    end
    
    if nargin < 4 || isempty(MinAbsDeltaAUC)
    
        MinAbsDeltaAUC = 0.01;
    end
    
    validateattributes(Alpha,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1}, ...
        mfilename,'Alpha');
    
    validateattributes(MinAbsDeltaAUC,{'numeric'}, ...
        {'real','finite','scalar','nonnegative'}, ...
        mfilename,'MinAbsDeltaAUC');
    
    Alpha = double(Alpha);
    
    MinAbsDeltaAUC = double(MinAbsDeltaAUC);
    
    assert(isstruct(ReferenceArchive) && ...
        isscalar(ReferenceArchive), ...
        'ReferenceArchive must be a scalar structure.');
    
    assert(iscell(AffinityArchives) && ...
        isvector(AffinityArchives) && ...
        numel(AffinityArchives) == 24, ...
        'Exactly 24 affinity archives are required.');
    
    AffinityArchives = reshape(AffinityArchives,1,[]);
    
    
    
    %% 2. Define the historical factorial design
    
    
    %% 2.1. Atlas and spectral support
    
    AtlasScale = 3;
    
    NumRegions = 216;
    
    ReferencePropertyIndex = 3;
    
    ReferencePropertyName = 'NormalizedFiberDensity';
    
    ExpectedRegionIndices = [1:108,136:243]';
    
    KValues = [5:2:215,216]';
    
    SpectralFractions = KValues/NumRegions;
    
    NumCutoffs = numel(KValues);
    
    
    %% 2.2. Factorial configuration identifiers
    
    KernelNames = {'cosine','gaussian','spearman'};
    
    KernelFields = {'COS','GAU','SPE'};
    
    KernelDisplayNames = {'Cosine','Gaussian','Spearman'};
    
    MethodNames = {'knn','mst'};
    
    MethodFields = {'KNN','MST'};
    
    DensityLevels = [0.1,0.2,0.3,0.4];
    
    DensityPercentages = [10,20,30,40];
    
    NumKernels = numel(KernelNames);
    
    NumMethods = numel(MethodNames);
    
    NumDensities = numel(DensityLevels);
    
    NumAffinityConfigurations = ...
        NumKernels*NumMethods*NumDensities;
    
    NumConfigurations = 1+NumAffinityConfigurations;
    
    
    %% 2.3. Primary scientific contrasts
    
    ComparisonNames = { ...
        'Cosine_minus_Raw', ...
        'Gaussian_minus_Raw', ...
        'Spearman_minus_Raw', ...
        'KNN_minus_MST', ...
        'DensityTrend'};
    
    ContrastNames = { ...
        'Cosine mean vs Raw', ...
        'Gaussian mean vs Raw', ...
        'Spearman mean vs Raw', ...
        'KNN minus MST', ...
        'Density linear trend per 10%'};
    
    NumContrasts = numel(ComparisonNames);
    
    ContrastUnits = { ...
        'Normalized AUC', ...
        'Normalized AUC', ...
        'Normalized AUC', ...
        'Normalized AUC', ...
        'Normalized AUC per 10 percentage points'};
    
    
    %% 2.4. Density regression weights
    
    DensityCoordinates = (1:NumDensities)';
    
    CenteredCoordinates = DensityCoordinates ...
        -mean(DensityCoordinates);
    
    DensityTrendWeights = CenteredCoordinates ...
        /sum(CenteredCoordinates.^2);
    
    
    
    %% 3. Validate the reference archive
    
    
    %% 3.1. Shared statistical input validation
    
    Info = Paper3_ValidateStatisticalInputs( ...
        ReferenceArchive);
    
    NumSplits = Info.NumSplits;
    
    FactorNames = Info.FactorNames;
    
    SessionNames = Info.SessionNames;
    
    DirectionNames = Info.DirectionNames;
    
    NumFactors = numel(FactorNames);
    
    NumSessions = numel(SessionNames);
    
    NumDirections = numel(DirectionNames);
    
    CognitionIndex = Info.CognitionIndex;
    
    NormalizedFactorNames = lower(regexprep( ...
        string(FactorNames),'[\s_-]',''));
    
    ProcessingSpeedIndex = find(strcmp( ...
        NormalizedFactorNames,'processingspeed'));
    
    assert(isscalar(ProcessingSpeedIndex), ...
        'Exactly one Processing Speed factor is required.');
    
    
    %% 3.2. Reference property identity
    
    ReferenceResults = ReferenceArchive.Results;
    
    assert(isfield(ReferenceResults,'PropertyIndex'), ...
        'Missing reference property index.');
    
    assert(isfield(ReferenceResults,'PropertyName'), ...
        'Missing reference property name.');
    
    assert(isequal(ReferenceResults.PropertyIndex, ...
        ReferencePropertyIndex), ...
        'Incorrect reference structural property index.');
    
    assert(strcmp(ReferenceResults.PropertyName, ...
        ReferencePropertyName), ...
        'Incorrect reference structural property name.');
    
    assert(~isfield(ReferenceResults,'AffinityKernel'), ...
        'Reference archive must not be an affinity archive.');
    
    assert(~isfield(ReferenceResults,'BasisType'), ...
        'Reference archive must use individualized harmonics.');
    
    assert(~isfield(ReferenceResults,'Sparsification'), ...
        'Reference archive must use the raw connectome.');
    
    assert(~isfield(ReferenceResults,'TargetDensity'), ...
        'Reference archive must not specify affinity density.');
    
    
    %% 3.3. Reference atlas and spectral conventions
    
    ValidateConfiguration( ...
        ReferenceArchive,Info.ArchiveA, ...
        AtlasScale,NumRegions,ExpectedRegionIndices, ...
        KValues,SpectralFractions,'Raw');
    
    
    
    %% 4. Identify affinity configurations
    
    
    %% 4.1. Initialize canonical configuration metadata
    
    % Canonical ordering:
    %
    %   Raw
    %   Cosine   x KNN/MST x Density
    %   Gaussian x KNN/MST x Density
    %   Spearman x KNN/MST x Density
    %
    % Density varies fastest, followed by method
    % and then kernel.
    
    ConfigurationFields = cell(1,NumConfigurations);
    
    ConfigurationNames = cell(1,NumConfigurations);
    
    ArchiveIdentifiers = cell(1,NumConfigurations);
    
    ConfigurationFields{1} = 'Raw';
    
    ConfigurationNames{1} = 'Raw';
    
    ArchiveIdentifiers{1} = ...
        'NormalizedFiberDensity';
    
    ConfigurationKernelIndex = zeros(NumConfigurations,1);
    
    ConfigurationMethodIndex = zeros(NumConfigurations,1);
    
    ConfigurationDensityIndex = zeros(NumConfigurations,1);
    
    ConfigurationKernel = strings(NumConfigurations,1);
    
    ConfigurationMethod = strings(NumConfigurations,1);
    
    ConfigurationDensity = nan(NumConfigurations,1);
    
    ConfigurationParameter = cell(NumConfigurations,1);
    
    ConfigurationKernel(1) = "Raw";
    
    ConfigurationMethod(1) = "None";
    
    FactorialConfigurationIndex = nan( ...
        NumKernels,NumMethods,NumDensities);
    
    p = 1;
    
    for k = 1:NumKernels
    
        for m = 1:NumMethods
    
            for q = 1:NumDensities
    
                p = p+1;
    
                FactorialConfigurationIndex(k,m,q) = p;
    
                ConfigurationFields{p} = sprintf( ...
                    '%s_%s_%d', ...
                    KernelFields{k},MethodFields{m}, ...
                    DensityPercentages(q));
    
                ConfigurationNames{p} = sprintf( ...
                    '%s%s%d', ...
                    KernelDisplayNames{k},MethodFields{m}, ...
                    DensityPercentages(q));
    
                ArchiveIdentifiers{p} = sprintf( ...
                    '%s_%s_%02d', ...
                    KernelNames{k},MethodNames{m}, ...
                    DensityPercentages(q));
    
                ConfigurationKernelIndex(p) = k;
    
                ConfigurationMethodIndex(p) = m;
    
                ConfigurationDensityIndex(p) = q;
    
                ConfigurationKernel(p) = ...
                    string(KernelNames{k});
    
                ConfigurationMethod(p) = ...
                    string(MethodNames{m});
    
                ConfigurationDensity(p) = ...
                    DensityLevels(q);
    
                if strcmp(KernelNames{k},'gaussian')
    
                    ConfigurationParameter{p} = 1;
    
                else
    
                    ConfigurationParameter{p} = [];
                end
            end
        end
    end
    
    
    %% 4.2. Identify each supplied archive
    
    OrderedArchives = cell(1,NumConfigurations);
    
    OrderedArchives{1} = ReferenceArchive;
    
    Seen = false(NumKernels,NumMethods,NumDensities);
    
    RequiredFields = { ...
        'PropertyIndex', ...
        'AffinityKernel', ...
        'Sparsification', ...
        'TargetDensity', ...
        'AffinityParameter'};
    
    for a = 1:NumAffinityConfigurations
    
        Current = AffinityArchives{a};
    
        assert(isstruct(Current) && isscalar(Current), ...
            'Affinity archive %d must be a scalar structure.',a);
    
        assert(isfield(Current,'Results') && ...
            isstruct(Current.Results) && ...
            isscalar(Current.Results), ...
            'Missing or invalid Results in affinity archive %d.',a);
    
        Z = Current.Results;
    
        for f = 1:numel(RequiredFields)
    
            Field = RequiredFields{f};
    
            assert(isfield(Z,Field), ...
                'Missing %s in affinity archive %d.',Field,a);
        end
    
        assert(isequal(Z.PropertyIndex, ...
            ReferencePropertyIndex), ...
            'Incorrect structural property in affinity archive %d.',a);
    
        assert(~isfield(Z,'BasisType'), ...
            'Unexpected basis type in affinity archive %d.',a);
    
        assert(ischar(Z.AffinityKernel) && ...
            isrow(Z.AffinityKernel), ...
            'Invalid affinity kernel identifier in archive %d.',a);
    
        assert(ischar(Z.Sparsification) && ...
            isrow(Z.Sparsification), ...
            'Invalid sparsification identifier in archive %d.',a);
    
        k = find(strcmp(KernelNames,Z.AffinityKernel));
    
        m = find(strcmp(MethodNames,Z.Sparsification));
    
        assert(isscalar(k), ...
            'Unrecognized affinity kernel in archive %d.',a);
    
        assert(isscalar(m), ...
            'Unrecognized sparsification method in archive %d.',a);
    
        validateattributes(Z.TargetDensity,{'numeric'}, ...
            {'real','finite','scalar','>',0,'<=',1}, ...
            mfilename,'Results.TargetDensity');
    
        q = find(abs( ...
            DensityLevels-double(Z.TargetDensity)) <= 1e-12);
    
        assert(isscalar(q), ...
            'Unrecognized target density in archive %d.',a);
    
        p = FactorialConfigurationIndex(k,m,q);
    
        assert(isequal(Z.AffinityParameter, ...
            ConfigurationParameter{p}), ...
            'Incorrect affinity parameter for %s.', ...
            ConfigurationFields{p});
    
        assert(~Seen(k,m,q), ...
            'Duplicated affinity configuration: %s.', ...
            ConfigurationFields{p});
    
        Seen(k,m,q) = true;
    
        OrderedArchives{p} = Current;
    end
    
    assert(all(Seen(:)), ...
        'The affinity factorial design is incomplete.');
    
    assert(all(~cellfun(@isempty,OrderedArchives)), ...
        'One or more canonical configurations are missing.');
    
    
    %% 4.3. Assemble configuration metadata table
    
    ConfigurationIndex = (1:NumConfigurations)';
    
    IsReference = ConfigurationIndex == 1;
    
    ConfigurationMetadata = table( ...
        ConfigurationIndex, ...
        string(ConfigurationFields(:)), ...
        string(ConfigurationNames(:)), ...
        string(ArchiveIdentifiers(:)), ...
        IsReference, ...
        ConfigurationKernelIndex, ...
        ConfigurationMethodIndex, ...
        ConfigurationDensityIndex, ...
        ConfigurationKernel, ...
        ConfigurationMethod, ...
        ConfigurationDensity, ...
        ConfigurationParameter, ...
        'VariableNames',{ ...
            'ConfigurationIndex', ...
            'ConfigurationField', ...
            'ConfigurationName', ...
            'ArchiveIdentifier', ...
            'IsReference', ...
            'KernelIndex', ...
            'MethodIndex', ...
            'DensityIndex', ...
            'Kernel', ...
            'Method', ...
            'TargetDensity', ...
            'AffinityParameter'});
    
    
    
    %% 5. Verify prediction archive pairing
    
    ArchiveInfo = cell(1,NumConfigurations);
    
    ArchiveInfo{1} = Info.ArchiveA;
    
    for p = 2:NumConfigurations
    
        Current = OrderedArchives{p};
    
        PairInfo = Paper3_ValidateStatisticalInputs( ...
            ReferenceArchive,Current);
    
        assert(PairInfo.PairingVerified, ...
            'Archive pairing was not verified for %s.', ...
            ConfigurationFields{p});
    
        ValidateConfiguration( ...
            Current,PairInfo.ArchiveB, ...
            AtlasScale,NumRegions,ExpectedRegionIndices, ...
            KValues,SpectralFractions, ...
            ConfigurationFields{p});
    
        ArchiveInfo{p} = PairInfo.ArchiveB;
    end
    
    
    %% 5.1. Retain configuration-specific archive metadata
    
    for p = 1:NumConfigurations
    
        ArchiveInfo{p}.ConfigurationField = ...
            ConfigurationFields{p};
    
        ArchiveInfo{p}.ConfigurationName = ...
            ConfigurationNames{p};
    
        ArchiveInfo{p}.ArchiveIdentifier = ...
            ArchiveIdentifiers{p};
    
        ArchiveInfo{p}.PropertyIndex = ...
            ReferencePropertyIndex;
    
        ArchiveInfo{p}.IsReference = ...
            IsReference(p);
    
        ArchiveInfo{p}.AffinityKernel = ...
            char(ConfigurationKernel(p));
    
        ArchiveInfo{p}.Sparsification = ...
            char(ConfigurationMethod(p));
    
        ArchiveInfo{p}.TargetDensity = ...
            ConfigurationDensity(p);
    
        ArchiveInfo{p}.AffinityParameter = ...
            ConfigurationParameter{p};
    end
    
    
    
    %% 6. Integrate prediction performance
    
    
    %% 6.1. Initialize numerical outputs
    
    AUC = nan( ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections,NumConfigurations);
    
    MeanCurves = nan( ...
        NumCutoffs,NumFactors, ...
        NumSessions,NumDirections,NumConfigurations);
    
    
    %% 6.2. Historical double-precision integration
    
    for p = 1:NumConfigurations
    
        Z = OrderedArchives{p}.Results;
    
        Y = double(Z.R2);
    
        Integrated = GSPTB_ComputeNormalizedAUC( ...
            SpectralFractions,Y,1);
    
        AUC(:,:,:,:,p) = reshape( ...
            Integrated, ...
            NumSplits,NumFactors, ...
            NumSessions,NumDirections);
    
        MeanCurves(:,:,:,:,p) = reshape( ...
            mean(Y,2), ...
            NumCutoffs,NumFactors, ...
            NumSessions,NumDirections);
    end
    
    assert(all(isfinite(AUC(:))), ...
        'Nonfinite integrated prediction performance.');
    
    assert(all(isfinite(MeanCurves(:))), ...
        'Nonfinite mean prediction curves.');
    
    
    %% 6.3. Mean normalized AUC across partitions
    
    MeanAUC = reshape(mean(AUC,1), ...
        NumFactors,NumSessions, ...
        NumDirections,NumConfigurations);
    
    
    
    %% 7. Reconstruct the factorial AUC array
    
    % Dimensions:
    %
    %   Split x Factor x Session x Direction
    %   x Kernel x Method x Density
    
    FactorialAUC = nan( ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections, ...
        NumKernels,NumMethods,NumDensities);
    
    for k = 1:NumKernels
    
        for m = 1:NumMethods
    
            for q = 1:NumDensities
    
                p = FactorialConfigurationIndex(k,m,q);
    
                FactorialAUC(:,:,:,:,k,m,q) = ...
                    AUC(:,:,:,:,p);
            end
        end
    end
    
    assert(all(isfinite(FactorialAUC(:))), ...
        'Incomplete or nonfinite factorial AUC array.');
    
    RawIndex = 1;
    
    RawAUC = AUC(:,:,:,:,RawIndex);
    
    
    
    %% 8. Construct the five factorial contrasts
    
    
    %% 8.1. Initialize factorial marginal outputs
    
    KernelMeanAUC = nan( ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections,NumKernels);
    
    MethodMeanAUC = nan( ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections,NumMethods);
    
    ContrastDifferences = nan( ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections,NumContrasts);
    
    
    %% 8.2. Kernel marginal effects relative to Raw
    
    % Preserve the historical multidimensional mean
    % across sparsification methods and densities.
    
    for k = 1:NumKernels
    
        Current = reshape( ...
            FactorialAUC(:,:,:,:,k,:,:), ...
            NumSplits,NumFactors, ...
            NumSessions,NumDirections, ...
            NumMethods,NumDensities);
    
        KernelMean = mean(Current,[5 6]);
    
        KernelMeanAUC(:,:,:,:,k) = reshape( ...
            KernelMean, ...
            NumSplits,NumFactors, ...
            NumSessions,NumDirections);
    
        ContrastDifferences(:,:,:,:,k) = ...
            KernelMeanAUC(:,:,:,:,k)-RawAUC;
    end
    
    
    %% 8.3. KNN minus MST marginal effect
    
    % Average across kernels and densities.
    % Sparsification method remains in dimension 6.
    
    MethodMeans = mean(FactorialAUC,[5 7]);
    
    for m = 1:NumMethods
    
        MethodMeanAUC(:,:,:,:,m) = reshape( ...
            MethodMeans(:,:,:,:,1,m,:), ...
            NumSplits,NumFactors, ...
            NumSessions,NumDirections);
    end
    
    KNNMean = MethodMeanAUC(:,:,:,:,1);
    
    MSTMean = MethodMeanAUC(:,:,:,:,2);
    
    ContrastDifferences(:,:,:,:,4) = ...
        KNNMean-MSTMean;
    
    
    %% 8.4. Linear density trend
    
    % Average across kernels and sparsification
    % methods, retaining the four density levels.
    
    DensityMeanAUC = reshape( ...
        mean(FactorialAUC,[5 6]), ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections,NumDensities);
    
    % Preserve the historical sequential accumulation
    % of the weighted density marginal means.
    
    DensitySlope = zeros( ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections);
    
    for q = 1:NumDensities
    
        DensitySlope = DensitySlope ...
            +DensityTrendWeights(q) ...
            *DensityMeanAUC(:,:,:,:,q);
    end
    
    ContrastDifferences(:,:,:,:,5) = DensitySlope;
    
    assert(all(isfinite(ContrastDifferences(:))), ...
        'Nonfinite factorial contrast differences.');
    
    
    
    %% 9. Construct the primary inferential family
    
    
    %% 9.1. Initialize paired AUC contrast structures
    
    NumHypotheses = ...
        NumContrasts*NumSessions*NumDirections;
    
    Template = struct( ...
        'Name','', ...
        'Comparison','', ...
        'Session','', ...
        'Direction','', ...
        'X',[], ...
        'A',[], ...
        'B',[]);
    
    Contrasts = repmat(Template,NumHypotheses,1);
    
    HypothesisContrastIndex = zeros(NumHypotheses,1);
    
    HypothesisSessionIndex = zeros(NumHypotheses,1);
    
    HypothesisDirectionIndex = zeros(NumHypotheses,1);
    
    HypothesisContrastName = strings(NumHypotheses,1);
    
    HypothesisUnits = strings(NumHypotheses,1);
    
    ReferenceQuantity = strings(NumHypotheses,1);
    
    ComparisonQuantity = strings(NumHypotheses,1);
    
    
    %% 9.2. Populate the twenty primary hypotheses
    
    % Preserve historical hypothesis enumeration:
    %
    %   Direction -> Session -> Contrast
    %
    % All hypotheses concern Cognition.
    
    h = 0;
    
    for d = 1:NumDirections
    
        for s = 1:NumSessions
    
            for c = 1:NumContrasts
    
                h = h+1;
    
                switch c
    
                    case {1,2,3}
    
                        A = RawAUC(:,CognitionIndex,s,d);
    
                        B = KernelMeanAUC( ...
                            :,CognitionIndex,s,d,c);
    
                        ReferenceQuantity(h) = "Raw";
    
                        ComparisonQuantity(h) = ...
                            string(KernelDisplayNames{c}) ...
                            +" marginal mean";
    
                    case 4
    
                        A = MethodMeanAUC( ...
                            :,CognitionIndex,s,d,2);
    
                        B = MethodMeanAUC( ...
                            :,CognitionIndex,s,d,1);
    
                        ReferenceQuantity(h) = ...
                            "MST marginal mean";
    
                        ComparisonQuantity(h) = ...
                            "KNN marginal mean";
    
                    case 5
    
                        A = zeros(NumSplits,1);
    
                        B = DensitySlope( ...
                            :,CognitionIndex,s,d);
    
                        ReferenceQuantity(h) = "Zero";
    
                        ComparisonQuantity(h) = ...
                            "Linear density slope";
                end
    
                Contrasts(h).Name = sprintf( ...
                    '%s_%s_%s', ...
                    ComparisonNames{c}, ...
                    SessionNames{s},DirectionNames{d});
    
                Contrasts(h).Comparison = ...
                    ComparisonNames{c};
    
                Contrasts(h).Session = SessionNames{s};
    
                Contrasts(h).Direction = DirectionNames{d};
    
                Contrasts(h).X = SpectralFractions;
    
                Contrasts(h).A = A(:);
    
                Contrasts(h).B = B(:);
    
                ExpectedDifference = reshape( ...
                    ContrastDifferences( ...
                        :,CognitionIndex,s,d,c),[],1);
    
                assert(isequal( ...
                    Contrasts(h).B-Contrasts(h).A, ...
                    ExpectedDifference), ...
                    'Inconsistent paired factorial contrast.');
    
                HypothesisContrastIndex(h) = c;
    
                HypothesisSessionIndex(h) = s;
    
                HypothesisDirectionIndex(h) = d;
    
                HypothesisContrastName(h) = ...
                    string(ContrastNames{c});
    
                HypothesisUnits(h) = ...
                    string(ContrastUnits{c});
            end
        end
    end
    
    assert(h == NumHypotheses, ...
        'Incorrect number of primary hypotheses.');
    
    
    %% 9.3. Assemble hypothesis metadata
    
    ContrastMetadata = table( ...
        HypothesisContrastIndex, ...
        string({Contrasts.Name})', ...
        string({Contrasts.Comparison})', ...
        HypothesisContrastName, ...
        HypothesisSessionIndex, ...
        HypothesisDirectionIndex, ...
        ReferenceQuantity, ...
        ComparisonQuantity, ...
        HypothesisUnits, ...
        'VariableNames',{ ...
            'ContrastIndex', ...
            'Name', ...
            'Comparison', ...
            'ContrastName', ...
            'SessionIndex', ...
            'DirectionIndex', ...
            'ReferenceQuantity', ...
            'ComparisonQuantity', ...
            'EffectUnits'});
    
    
    
    %% 10. Perform primary statistical inference
    
    
    %% 10.1. Corrected resampled t-tests and Holm correction
    
    Tests = Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,Info,Alpha);
    
    assert(Tests.NumContrasts == NumHypotheses, ...
        'Incorrect primary statistical family size.');
    
    
    %% 10.2. Cross-session replication and reporting
    
    CrossSessionFindings = ...
        Paper3_ComputeCrossSessionFindings( ...
            Tests,MinAbsDeltaAUC);
    
    ExpectedNumFindings = NumContrasts*NumDirections;
    
    assert(numel(CrossSessionFindings) ...
        == ExpectedNumFindings, ...
        'Incorrect number of matched cross-session findings.');
    
    
    
    %% 11. Descriptive cross-session consistency
    
    
    %% 11.1. Mean prediction curve agreement
    
    CurveSpearman = nan( ...
        NumFactors,NumDirections,NumConfigurations);
    
    CurvePearson = nan( ...
        NumFactors,NumDirections,NumConfigurations);
    
    CurveMAD = nan( ...
        NumFactors,NumDirections,NumConfigurations);
    
    CurveBias = nan( ...
        NumFactors,NumDirections,NumConfigurations);
    
    for b = 1:NumFactors
    
        for d = 1:NumDirections
    
            for p = 1:NumConfigurations
    
                Curve_REST1 = ...
                    MeanCurves(:,b,1,d,p);
    
                Curve_REST2 = ...
                    MeanCurves(:,b,2,d,p);
    
                Consistency = Paper3_ComputeCurveConsistency( ...
                    SpectralFractions, ...
                    Curve_REST1,Curve_REST2);
    
                CurveSpearman(b,d,p) = ...
                    Consistency.SpearmanRho;
    
                CurvePearson(b,d,p) = ...
                    Consistency.PearsonR;
    
                CurveMAD(b,d,p) = ...
                    Consistency.MeanAbsoluteDifference;
    
                CurveBias(b,d,p) = ...
                    Consistency.BiasREST2MinusREST1;
            end
        end
    end
    
    
    %% 11.2. Configuration-ranking agreement
    
    RankingRho = nan(NumFactors,NumDirections);
    
    for b = 1:NumFactors
    
        for d = 1:NumDirections
    
            A = reshape(MeanAUC(b,1,d,:),[],1);
    
            B = reshape(MeanAUC(b,2,d,:),[],1);
    
            if all(A == A(1)) || all(B == B(1))
    
                RankingRho(b,d) = NaN;
    
            else
    
                RankingRho(b,d) = corr( ...
                    A,B,'Type','Spearman');
            end
        end
    end
    
    
    %% 11.3. Cross-session agreement of factorial effects
    
    ContrastEffectREST1 = reshape( ...
        mean(ContrastDifferences(:,:,1,:,:),1), ...
        NumFactors,NumDirections,NumContrasts);
    
    ContrastEffectREST2 = reshape( ...
        mean(ContrastDifferences(:,:,2,:,:),1), ...
        NumFactors,NumDirections,NumContrasts);
    
    ContrastSameSign = ...
        sign(ContrastEffectREST1) ...
        ==sign(ContrastEffectREST2) ...
        &ContrastEffectREST1~=0;
    
    
    
    %% 12. Construct historical behavioral summary tables
    
    Summary = BuildBehavioralSummary( ...
        ConfigurationNames,KValues, ...
        MeanAUC,MeanCurves, ...
        CurveSpearman,CurveMAD,CurveBias, ...
        CognitionIndex,ProcessingSpeedIndex);
    
    
    
    %% 13. Assemble analysis metadata
    
    Metadata = struct();
    
    Metadata.FormatVersion = 1;
    
    Metadata.Layer = 4;
    
    Metadata.LayerName = 'Affinity graph construction';
    
    Metadata.PredictionMetric = 'R2';
    
    Metadata.PrimaryFactor = 'Cognition';
    
    Metadata.NumConfigurations = NumConfigurations;
    
    Metadata.NumAffinityConfigurations = ...
        NumAffinityConfigurations;
    
    Metadata.NumScientificContrasts = NumContrasts;
    
    Metadata.NumHypotheses = NumHypotheses;
    
    Metadata.NumCrossSessionComparisons = ...
        ExpectedNumFindings;
    
    Metadata.IntegrationConvention = ...
        'Actual spectral fractions';
    
    Metadata.AggregationConvention = ...
        'AUC-first historical factorial aggregation';
    
    Metadata.PredictionIntegrationPrecision = 'double';
    
    Metadata.AtlasScale = AtlasScale;
    
    Metadata.IsCortexOnly = true;
    
    Metadata.ReferencePropertyIndex = ...
        ReferencePropertyIndex;
    
    Metadata.ReferencePropertyName = ...
        ReferencePropertyName;
    
    Metadata.PairingVerified = true;
    
    Metadata.DensityTrendUnits = ...
        'Normalized AUC per 10 percentage points';
    
    Metadata.DensityTrendStep = 0.1;
    
    Metadata.Alpha = Alpha;
    
    Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    
    
    %% 14. Assemble statistical outputs
    
    Stats = struct();
    
    
    %% 14.1. Analysis and configuration metadata
    
    Stats.Metadata = Metadata;
    
    Stats.ConfigurationFields = ConfigurationFields;
    
    Stats.ConfigurationNames = ConfigurationNames;
    
    Stats.ArchiveIdentifiers = ArchiveIdentifiers;
    
    Stats.ConfigurationMetadata = ConfigurationMetadata;
    
    Stats.ReferenceIndex = RawIndex;
    
    Stats.ReferencePropertyIndex = ReferencePropertyIndex;
    
    Stats.ReferencePropertyName = ReferencePropertyName;
    
    Stats.KernelNames = KernelNames;
    
    Stats.KernelDisplayNames = KernelDisplayNames;
    
    Stats.Kernels = KernelFields;
    
    Stats.MethodNames = MethodNames;
    
    Stats.Methods = MethodFields;
    
    Stats.DensityLevels = DensityLevels;
    
    Stats.Densities = DensityPercentages;
    
    Stats.FactorialConfigurationIndex = ...
        FactorialConfigurationIndex;
    
    Stats.NumRegions = NumRegions;
    
    Stats.FactorNames = FactorNames;
    
    Stats.SessionNames = SessionNames;
    
    Stats.DirectionNames = DirectionNames;
    
    Stats.SubjectIndices = Info.SubjectIndices;
    
    Stats.KValues = KValues;
    
    Stats.SpectralFractions = SpectralFractions;
    
    Stats.ArchiveInfo = ArchiveInfo;
    
    
    %% 14.2. Prediction performance
    
    Stats.AUC = AUC;
    
    Stats.MeanAUC = MeanAUC;
    
    Stats.MeanCurves = MeanCurves;
    
    Stats.RawAUC = RawAUC;
    
    
    %% 14.3. Factorial marginal effects
    
    Stats.FactorialAUC = FactorialAUC;
    
    Stats.KernelMeanAUC = KernelMeanAUC;
    
    Stats.MethodMeanAUC = MethodMeanAUC;
    
    Stats.DensityMeanAUC = DensityMeanAUC;
    
    Stats.DensityCoordinates = DensityCoordinates;
    
    Stats.DensityTrendWeights = DensityTrendWeights;
    
    Stats.DensitySlope = DensitySlope;
    
    Stats.ContrastDifferences = ContrastDifferences;
    
    Stats.ContrastEffectREST1 = ContrastEffectREST1;
    
    Stats.ContrastEffectREST2 = ContrastEffectREST2;
    
    Stats.ContrastSameSign = ContrastSameSign;
    
    
    %% 14.4. Cross-session descriptive statistics
    
    Stats.CurveSpearman = CurveSpearman;
    
    Stats.CurvePearson = CurvePearson;
    
    Stats.CurveMAD = CurveMAD;
    
    Stats.CurveBias = CurveBias;
    
    Stats.RankingRho = RankingRho;
    
    
    %% 14.5. Primary inferential statistics
    
    Stats.ComparisonNames = ComparisonNames;
    
    Stats.ContrastNames = ContrastNames;
    
    Stats.ContrastUnits = ContrastUnits;
    
    Stats.ContrastMetadata = ContrastMetadata;
    
    Stats.Tests = Tests;
    
    Stats.CrossSessionFindings = CrossSessionFindings;
    
    
    %% 14.6. Behavioral summaries
    
    Stats.Summary = Summary;
    
    
    %% 14.7. Resampling and reporting conventions
    
    Stats.Resampling = Info.CorrectionInfo;
    
    Stats.TestTrainRatio = ...
        mean(Info.NumTest./Info.NumTrain);
    
    Stats.CorrectionFactor = Info.Correction;
    
    Stats.Alpha = Alpha;
    
    Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    Stats.Notes = { ...
        ['Primary inference concerns Cognition ' ...
         'only.']; ...
        ['All 20 primary hypotheses enter one ' ...
         'Holm correction family.']; ...
        ['Prediction arrays are converted to double ' ...
         'precision before AUC integration.']; ...
        ['Factorial aggregation is performed after ' ...
         'normalized AUC integration.']; ...
        ['Density slopes express normalized AUC ' ...
         'change per ten percentage points of ' ...
         'target density.']; ...
        ['The minimum effect magnitude criterion ' ...
         'applies to all five planned contrasts.']; ...
        ['Cross-session replication concerns ' ...
         'repeated acquisitions from the same ' ...
         'participant cohort.']; ...
        ['Structure-function similarity summaries ' ...
         'are computed separately.']};
end



%% Local functions

function ValidateConfiguration( ...
    Archive,ArchiveInfo, ...
    AtlasScale,NumRegions,RegionIndices, ...
    KValues,SpectralFractions,Name)
% Verify the Layer 4-specific atlas, spectral
% and prediction conventions.



    %% A. Atlas configuration

    assert(ArchiveInfo.Scale == AtlasScale, ...
        'Incorrect atlas scale for %s.',Name);

    assert(ArchiveInfo.IsCortexOnly, ...
        'Noncortical regions included in %s.',Name);

    assert(ArchiveInfo.NumRegions == NumRegions, ...
        'Incorrect number of regions for %s.',Name);

    assert(isequal( ...
        double(ArchiveInfo.RegionIndices(:)), ...
        double(RegionIndices(:))), ...
        'Incorrect cortical region ordering for %s.',Name);



    %% B. Spectral configuration

    assert(ArchiveInfo.NumConfigurations == 1, ...
        'Expected one prediction configuration for %s.',Name);

    assert(isequal( ...
        double(ArchiveInfo.KValues(:)), ...
        double(KValues(:))), ...
        'Incorrect spectral cutoff grid for %s.',Name);

    ActualFractions = double( ...
        ArchiveInfo.ActualSpectralFractions(:));

    assert(isequal(size(ActualFractions), ...
        size(SpectralFractions)), ...
        'Incorrect spectral fraction dimensions for %s.',Name);

    assert(all(abs( ...
        ActualFractions-SpectralFractions) <= 1e-12), ...
        'Incorrect spectral fractions for %s.',Name);



    %% C. Prediction values

    Z = Archive.Results;

    assert(isa(Z.R2,'single') || isa(Z.R2,'double'), ...
        'Unsupported prediction precision for %s.',Name);

    assert(all(isfinite(Z.R2(:))), ...
        'Nonfinite prediction values for %s.',Name);
end



function Summary = BuildBehavioralSummary( ...
    ConfigurationNames,KValues, ...
    MeanAUC,MeanCurves, ...
    CurveSpearman,CurveMAD,CurveBias, ...
    CognitionIndex,ProcessingSpeedIndex)
% Construct behavioral summaries using the
% historical Layer 4 table conventions.



    %% A. Initialize summary arrays

    NumConfigurations = numel(ConfigurationNames);

    NumCutoffs = numel(KValues);

    NumBehaviorRows = NumConfigurations*2*2;

    NumConsistencyRows = NumConfigurations*2;

    BehaviorAffinity = strings(NumBehaviorRows,1);

    BehaviorSession = zeros(NumBehaviorRows,1);

    BehaviorDirection = zeros(NumBehaviorRows,1);

    CognitionAUC = nan(NumBehaviorRows,1);

    CognitionMaxR2 = nan(NumBehaviorRows,1);

    CognitionKAtMax = nan(NumBehaviorRows,1);

    ProcessingSpeedMaxR2 = nan(NumBehaviorRows,1);

    ProcessingSpeedKAtMax = nan(NumBehaviorRows,1);

    ProcessingSpeedNumPositive = zeros(NumBehaviorRows,1);

    ProcessingSpeedFracPositive = nan(NumBehaviorRows,1);

    ConsistencyAffinity = strings(NumConsistencyRows,1);

    ConsistencyDirection = zeros(NumConsistencyRows,1);

    ConsistencySpearman = nan(NumConsistencyRows,1);

    ConsistencyMAD = nan(NumConsistencyRows,1);

    ConsistencyBias = nan(NumConsistencyRows,1);



    %% B. Populate historical summary rows

    % Historical enumeration:
    %
    %   Configuration -> Session -> Direction
    %
    % Cross-session enumeration:
    %
    %   Configuration -> Direction

    i = 0;

    j = 0;

    for p = 1:NumConfigurations

        for s = 1:2

            for d = 1:2

                i = i+1;

                BehaviorAffinity(i) = ...
                    string(ConfigurationNames{p});

                BehaviorSession(i) = s;

                BehaviorDirection(i) = d;

                CognitionCurve = ...
                    MeanCurves(:,CognitionIndex,s,d,p);

                [Peak,Index] = max(CognitionCurve);

                CognitionAUC(i) = ...
                    MeanAUC(CognitionIndex,s,d,p);

                CognitionMaxR2(i) = Peak;

                CognitionKAtMax(i) = KValues(Index);

                ProcessingSpeedCurve = MeanCurves( ...
                    :,ProcessingSpeedIndex,s,d,p);

                [Peak,Index] = max(ProcessingSpeedCurve);

                ProcessingSpeedMaxR2(i) = Peak;

                ProcessingSpeedKAtMax(i) = KValues(Index);

                ProcessingSpeedNumPositive(i) = ...
                    nnz(ProcessingSpeedCurve > 0);

                ProcessingSpeedFracPositive(i) = ...
                    ProcessingSpeedNumPositive(i)/NumCutoffs;
            end
        end

        for d = 1:2

            j = j+1;

            ConsistencyAffinity(j) = ...
                string(ConfigurationNames{p});

            ConsistencyDirection(j) = d;

            ConsistencySpearman(j) = ...
                CurveSpearman(CognitionIndex,d,p);

            ConsistencyMAD(j) = ...
                CurveMAD(CognitionIndex,d,p);

            ConsistencyBias(j) = ...
                CurveBias(CognitionIndex,d,p);
        end
    end

    assert(i == NumBehaviorRows);

    assert(j == NumConsistencyRows);



    %% C. Assemble historical summary tables

    Summary = struct();

    Summary.BehaviorCognition = table( ...
        BehaviorAffinity, ...
        BehaviorSession, ...
        BehaviorDirection, ...
        CognitionAUC, ...
        CognitionMaxR2, ...
        CognitionKAtMax, ...
        'VariableNames',{ ...
            'Affinity', ...
            'Session', ...
            'Direction', ...
            'AUC', ...
            'MaxR2', ...
            'KAtMax'});

    Summary.BehaviorProcessingSpeed = table( ...
        BehaviorAffinity, ...
        BehaviorSession, ...
        BehaviorDirection, ...
        ProcessingSpeedMaxR2, ...
        ProcessingSpeedKAtMax, ...
        ProcessingSpeedNumPositive, ...
        ProcessingSpeedFracPositive, ...
        'VariableNames',{ ...
            'Affinity', ...
            'Session', ...
            'Direction', ...
            'MaxR2', ...
            'KAtMax', ...
            'NumPositive', ...
            'FracPositive'});

    Summary.CrossSession = table( ...
        ConsistencyAffinity, ...
        ConsistencyDirection, ...
        ConsistencySpearman, ...
        ConsistencyMAD, ...
        ConsistencyBias, ...
        'VariableNames',{ ...
            'Affinity', ...
            'Direction', ...
            'Spearman', ...
            'MAD', ...
            'Bias'});
end