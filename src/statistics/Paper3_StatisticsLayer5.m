function Stats = Paper3_StatisticsLayer5( ...
    Archives,Alpha,MinAbsDeltaAUC)
% PAPER3_STATISTICSLAYER5 Statistical analysis of graph
% shift operators and diffusion embeddings.
%
% SYNTAX
%
%   Stats = Paper3_StatisticsLayer5(Archives)
%
%   Stats = Paper3_StatisticsLayer5( ...
%       Archives,Alpha,MinAbsDeltaAUC)
%
% DESCRIPTION
%
%   Computes descriptive and inferential statistics
%   for the seven Layer 5 prediction configurations.
%
%   Six alternative graph shift operators are
%   compared against the normalized Laplacian.
%
%   Primary inference is restricted to Cognition.
%   The 24 planned hypotheses are corrected jointly
%   using Holm's procedure.
%
% INPUTS
%
%   Archives
%       Seven-element cell vector containing loaded
%       prediction archives, each with Results,
%       PredOpts and Cfg.
%
%       Archives may be supplied in arbitrary order.
%       Configuration identity is established from
%       the stored graph operator metadata.
%
%   Alpha
%       Significance threshold. Default: 0.05.
%
%   MinAbsDeltaAUC
%       Minimum absolute normalized AUC difference
%       required in both sessions for main-text
%       reporting. Default: 0.01.
%
% OUTPUTS
%
%   Stats
%       Structure containing configuration metadata,
%       normalized AUC values, mean prediction curves,
%       paired contrasts, corrected resampled tests,
%       cross-session reporting criteria, descriptive
%       agreement measures and behavioral summaries.
%
% NOTES
%
%   - The normalized Laplacian is the reference.
%
%   - Diffusion embedding with alpha = 0 is retained
%     as a separate configuration.
%
%   - All prediction arrays are converted to double
%     before integration and averaging, following
%     the historical Layer 5 statistical analysis.
%
%   - Integration uses actual spectral fractions
%     K/216, including the nonuniform terminal step.
%
%   - Resampling correction uses realized outer
%     training and testing partition sizes.
%
%   - The two resting-state sessions contain the
%     same participants and do not constitute
%     independent replication samples.
%
%   - Individual confidence intervals are not
%     adjusted for multiplicity.
%
%   - Structural and functional similarity summaries
%     are computed separately.
%
% DEPENDENCIES
%
%   Paper3_ValidateStatisticalInputs
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%   GSPTB_ComputeNormalizedAUC
%
% SEE ALSO
%
%   Paper3_StatisticsLayer3,
%   Paper3_StatisticsLayer4,
%   Validate_StatisticsLayer5.



    %% 1. Validate input arguments
    
    if nargin < 2 || isempty(Alpha)
        Alpha = 0.05;
    end
    
    if nargin < 3 || isempty(MinAbsDeltaAUC)
        MinAbsDeltaAUC = 0.01;
    end
    
    validateattributes(Alpha,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});
    
    validateattributes(MinAbsDeltaAUC,{'numeric'}, ...
        {'real','finite','scalar','nonnegative'});
    
    assert(iscell(Archives) && isvector(Archives) ...
        && numel(Archives) == 7, ...
        'Exactly seven Layer 5 archives are required.');
    
    Archives = reshape(Archives,1,[]);
    
    Alpha = double(Alpha);
    
    MinAbsDeltaAUC = double(MinAbsDeltaAUC);
    
    
    
    %% 2. Define the canonical configuration order
    
    ConfigurationFields = { ...
        'NormL', ...
        'UnnormL', ...
        'Adj', ...
        'Mod', ...
        'Diff0', ...
        'Diff05', ...
        'Diff1'};
    
    ConfigurationNames = { ...
        'Normalized Laplacian', ...
        'Unnormalized Laplacian', ...
        'Adjacency', ...
        'Modularity', ...
        'Diffusion 0', ...
        'Diffusion 0.5', ...
        'Diffusion 1'};
    
    ArchiveIdentifiers = { ...
        'Normalized', ...
        'Laplacian', ...
        'Adjacency', ...
        'Modularity', ...
        'Diffusion_0', ...
        'Diffusion_05', ...
        'Diffusion_1'};
    
    GSONames = { ...
        'normalized', ...
        'laplacian', ...
        'adjacency', ...
        'modularity', ...
        'diffusion', ...
        'diffusion', ...
        'diffusion'};
    
    AlphaLevels = [0,0,0,0,0,0.5,1];
    
    EigenvalueOrders = { ...
        'ascend', ...
        'ascend', ...
        'descend', ...
        'descend', ...
        'descend', ...
        'descend', ...
        'descend'};
    
    NumConfigurations = 7;
    
    ReferenceIndex = 1;
    
    ReferencePropertyIndex = 3;
    
    ReferencePropertyName = 'NormalizedFiberDensity';
    
    ContrastIndices = 2:7;
    
    NumContrasts = numel(ContrastIndices);
    
    
    
    %% 3. Identify and reorder prediction archives
    
    
    %% 3.1. Identify configurations from metadata
    
    CanonicalArchives = cell(1,NumConfigurations);
    
    Occupied = false(1,NumConfigurations);
    
    RequiredMetadata = { ...
        'PropertyIndex', ...
        'GraphShiftOperator', ...
        'Alpha', ...
        'EigenvalueOrder'};
    
    for a = 1:numel(Archives)
    
        Current = Archives{a};
    
        assert(isstruct(Current) && isscalar(Current), ...
            'Each archive must be a scalar structure.');
    
        assert(isfield(Current,'Results') ...
            && isstruct(Current.Results) ...
            && isscalar(Current.Results), ...
            'Each archive must contain a Results structure.');
    
        Results = Current.Results;
    
        assert(all(isfield(Results,RequiredMetadata)), ...
            'Missing Layer 5 configuration metadata.');
    
        assert(isequal( ...
            double(Results.PropertyIndex), ...
            ReferencePropertyIndex), ...
            'Unexpected structural property index.');
    
        assert(~isfield(Results,'BasisType') ...
            && ~isfield(Results,'AffinityKernel'), ...
            'Unexpected basis or affinity configuration.');
    
        validateattributes(Results.Alpha,{'numeric'}, ...
            {'real','finite','scalar'});
    
        Operator = Results.GraphShiftOperator;
    
        Order = Results.EigenvalueOrder;
    
        assert(ischar(Operator) && isrow(Operator), ...
            'Invalid graph shift operator metadata.');
    
        assert(ischar(Order) && isrow(Order), ...
            'Invalid eigenvalue order metadata.');
    
        Match = find( ...
            strcmp(GSONames,Operator) ...
            &AlphaLevels == double(Results.Alpha));
    
        assert(isscalar(Match), ...
            'Unrecognized Layer 5 configuration.');
    
        assert(strcmp(Order,EigenvalueOrders{Match}), ...
            'Unexpected eigenvalue sorting convention.');
    
        assert(~Occupied(Match), ...
            'Duplicate Layer 5 configuration.');
    
        CanonicalArchives{Match} = Current;
    
        Occupied(Match) = true;
    end
    
    assert(all(Occupied), ...
        'The Layer 5 configuration set is incomplete.');
    
    
    %% 3.2. Construct configuration metadata
    
    ConfigurationMetadata = table( ...
        (1:NumConfigurations)', ...
        string(ConfigurationFields(:)), ...
        string(ConfigurationNames(:)), ...
        string(ArchiveIdentifiers(:)), ...
        (1:NumConfigurations)' == ReferenceIndex, ...
        repmat(ReferencePropertyIndex,NumConfigurations,1), ...
        string(GSONames(:)), ...
        AlphaLevels(:), ...
        string(EigenvalueOrders(:)), ...
        'VariableNames',{ ...
            'ConfigurationIndex', ...
            'ConfigurationField', ...
            'ConfigurationName', ...
            'ArchiveIdentifier', ...
            'IsReference', ...
            'PropertyIndex', ...
            'GraphShiftOperator', ...
            'Alpha', ...
            'EigenvalueOrder'});
    
    
    
    %% 4. Validate statistical compatibility
    
    
    %% 4.1. Validate the reference archive
    
    ReferenceArchive = CanonicalArchives{ReferenceIndex};
    
    Info = Paper3_ValidateStatisticalInputs( ...
        ReferenceArchive);
    
    NumRegions = 216;
    
    ExpectedRegionIndices = [1:108,136:243]';
    
    KValues = [5:2:215,216]';
    
    SpectralFractions = KValues/NumRegions;
    
    NumCutoffs = numel(KValues);
    
    NumSplits = Info.NumSplits;
    
    FactorNames = Info.FactorNames;
    
    SessionNames = Info.SessionNames;
    
    DirectionNames = Info.DirectionNames;
    
    SubjectIndices = Info.SubjectIndices;
    
    NumFactors = numel(FactorNames);
    
    CognitionIndex = Info.CognitionIndex;
    
    ProcessingSpeedIndex = find( ...
        strcmp(FactorNames,'ProcessingSpeed'));
    
    assert(isscalar(ProcessingSpeedIndex), ...
        'Processing Speed factor not found.');
    
    
    %% 4.2. Validate every configuration and pairing
    
    ArchiveInfo = cell(1,NumConfigurations);
    
    for p = 1:NumConfigurations
    
        Current = CanonicalArchives{p};
    
        if p == ReferenceIndex
    
            CurrentInfo = Info.ArchiveA;
    
        else
    
            PairInfo = Paper3_ValidateStatisticalInputs( ...
                ReferenceArchive,Current);
    
            assert(PairInfo.PairingVerified, ...
                'Archive pairing could not be verified.');
    
            CurrentInfo = PairInfo.ArchiveB;
    
        end
    
        assert(CurrentInfo.Scale == 3, ...
            'Layer 5 requires atlas scale 3.');
    
        assert(CurrentInfo.IsCortexOnly, ...
            'Layer 5 requires cortex-only data.');
    
        assert(CurrentInfo.NumRegions == NumRegions, ...
            'Unexpected number of regions.');
    
        assert(isequal( ...
            double(CurrentInfo.RegionIndices(:)), ...
            ExpectedRegionIndices), ...
            'Unexpected regional ordering.');
    
        assert(CurrentInfo.NumConfigurations == 1, ...
            'Each archive must contain one configuration.');
    
        assert(isequal( ...
            double(CurrentInfo.KValues(:)),KValues), ...
            'Unexpected spectral cutoff grid.');
    
        CurrentFractions = double( ...
            CurrentInfo.ActualSpectralFractions(:));
    
        assert(numel(CurrentFractions) == NumCutoffs ...
            && all(abs(CurrentFractions ...
            -SpectralFractions) <= 1e-12), ...
            'Unexpected spectral integration coordinates.');
    
        Y = Current.Results.R2;
    
        assert(isa(Y,'single') || isa(Y,'double'), ...
            'Prediction arrays must be single or double.');
    
        assert(all(isfinite(Y(:))), ...
            'Layer 5 prediction arrays must be finite.');
    
        CurrentInfo.ConfigurationField = ...
            ConfigurationFields{p};
    
        CurrentInfo.ConfigurationName = ...
            ConfigurationNames{p};
    
        CurrentInfo.ArchiveIdentifier = ...
            ArchiveIdentifiers{p};
    
        CurrentInfo.PropertyIndex = ...
            ReferencePropertyIndex;
    
        CurrentInfo.IsReference = ...
            p == ReferenceIndex;
    
        CurrentInfo.GraphShiftOperator = GSONames{p};
    
        CurrentInfo.Alpha = AlphaLevels(p);
    
        CurrentInfo.EigenvalueOrder = ...
            EigenvalueOrders{p};
    
        ArchiveInfo{p} = CurrentInfo;
    end
    
    
    
    %% 5. Compute normalized AUC and mean prediction curves
    
    AUC = zeros( ...
        NumSplits,NumFactors,2,2,NumConfigurations);
    
    MeanCurves = zeros( ...
        NumCutoffs,NumFactors,2,2,NumConfigurations);
    
    for p = 1:NumConfigurations
    
        % Historical Layer 5 convention: convert the
        % prediction arrays to double before integration
        % and averaging.
    
        Y = double(CanonicalArchives{p}.Results.R2);
    
        Y = reshape(Y, ...
            NumCutoffs,NumSplits,NumFactors,2,2);
    
        CurrentAUC = GSPTB_ComputeNormalizedAUC( ...
            SpectralFractions,Y,1);
    
        AUC(:,:,:,:,p) = reshape( ...
            CurrentAUC,NumSplits,NumFactors,2,2);
    
        MeanCurves(:,:,:,:,p) = reshape( ...
            mean(Y,2),NumCutoffs,NumFactors,2,2);
    end
    
    MeanAUC = reshape(mean(AUC,1), ...
        NumFactors,2,2,NumConfigurations);
    
    ReferenceAUC = AUC(:,:,:,:,ReferenceIndex);
    
    
    
    %% 6. Compute cross-session descriptive agreement
    
    
    %% 6.1. Prediction curve agreement
    
    CurveSpearman = nan(NumFactors,2,NumConfigurations);
    
    CurvePearson = nan(NumFactors,2,NumConfigurations);
    
    CurveMAD = nan(NumFactors,2,NumConfigurations);
    
    CurveBias = nan(NumFactors,2,NumConfigurations);
    
    for b = 1:NumFactors
    
        for d = 1:2
    
            for p = 1:NumConfigurations
    
                CurveREST1 = MeanCurves(:,b,1,d,p);
    
                CurveREST2 = MeanCurves(:,b,2,d,p);
    
                Agreement = Paper3_ComputeCurveConsistency( ...
                    SpectralFractions,CurveREST1,CurveREST2);
    
                CurveSpearman(b,d,p) = ...
                    Agreement.SpearmanRho;
    
                CurvePearson(b,d,p) = ...
                    Agreement.PearsonR;
    
                CurveMAD(b,d,p) = ...
                    Agreement.MeanAbsoluteDifference;
    
                CurveBias(b,d,p) = ...
                    Agreement.BiasREST2MinusREST1;
            end
        end
    end
    
    
    %% 6.2. Configuration-ranking agreement
    
    RankingRho = nan(NumFactors,2);
    
    for b = 1:NumFactors
    
        for d = 1:2
    
            A = reshape(MeanAUC(b,1,d,:),[],1);
    
            B = reshape(MeanAUC(b,2,d,:),[],1);
    
            % Spearman correlation is undefined when
            % either configuration vector is constant.
    
            if all(A == A(1)) || all(B == B(1))
                continue;
            end
    
            RankingRho(b,d) = corr(A,B,'Type','Spearman');
        end
    end
    
    
    
    %% 7. Construct paired alternative-reference contrasts
    
    
    %% 7.1. Define contrast identities
    
    ComparisonNames = cell(1,NumContrasts);
    
    ContrastNames = cell(1,NumContrasts);
    
    ContrastUnits = repmat( ...
        {'Normalized AUC'},1,NumContrasts);
    
    for c = 1:NumContrasts
    
        p = ContrastIndices(c);
    
        ComparisonNames{c} = sprintf( ...
            '%s_minus_%s', ...
            ConfigurationFields{p}, ...
            ConfigurationFields{ReferenceIndex});
    
        ContrastNames{c} = sprintf( ...
            '%s minus %s', ...
            ConfigurationNames{p}, ...
            ConfigurationNames{ReferenceIndex});
    end
    
    
    %% 7.2. Compute split-wise paired differences
    
    ContrastDifferences = zeros( ...
        NumSplits,NumFactors,2,2,NumContrasts);
    
    for c = 1:NumContrasts
    
        p = ContrastIndices(c);
    
        ContrastDifferences(:,:,:,:,c) = ...
            AUC(:,:,:,:,p)-ReferenceAUC;
    end
    
    
    %% 7.3. Compute descriptive contrast agreement
    
    ContrastEffectREST1 = reshape( ...
        mean(ContrastDifferences(:,:,1,:,:),1), ...
        NumFactors,2,NumContrasts);
    
    ContrastEffectREST2 = reshape( ...
        mean(ContrastDifferences(:,:,2,:,:),1), ...
        NumFactors,2,NumContrasts);
    
    ContrastSameSign = ...
        (ContrastEffectREST1 > 0 ...
        &ContrastEffectREST2 > 0) ...
        |(ContrastEffectREST1 < 0 ...
        &ContrastEffectREST2 < 0);
    
    
    
    %% 8. Construct the primary inferential family
    
    NumHypotheses = NumContrasts*2*2;
    
    Template = struct( ...
        'Name','', ...
        'Comparison','', ...
        'Session','', ...
        'Direction','', ...
        'X',[], ...
        'A',[], ...
        'B',[]);
    
    Contrasts = repmat(Template,NumHypotheses,1);
    
    MetadataContrastIndex = zeros(NumHypotheses,1);
    
    MetadataConfigurationIndex = zeros(NumHypotheses,1);
    
    MetadataSessionIndex = zeros(NumHypotheses,1);
    
    MetadataDirectionIndex = zeros(NumHypotheses,1);
    
    MetadataName = strings(NumHypotheses,1);
    
    MetadataComparison = strings(NumHypotheses,1);
    
    MetadataContrastName = strings(NumHypotheses,1);
    
    MetadataReferenceQuantity = strings(NumHypotheses,1);
    
    MetadataComparisonQuantity = strings(NumHypotheses,1);
    
    MetadataEffectUnits = strings(NumHypotheses,1);
    
    h = 0;
    
    for d = 1:2
    
        for s = 1:2
    
            for c = 1:NumContrasts
    
                h = h+1;
    
                p = ContrastIndices(c);
    
                Name = sprintf('%s_%s_%s', ...
                    ComparisonNames{c}, ...
                    SessionNames{s}, ...
                    DirectionNames{d});
    
                Contrasts(h).Name = Name;
    
                Contrasts(h).Comparison = ...
                    ComparisonNames{c};
    
                Contrasts(h).Session = SessionNames{s};
    
                Contrasts(h).Direction = DirectionNames{d};
    
                Contrasts(h).X = SpectralFractions;
    
                Contrasts(h).A = ...
                    AUC(:,CognitionIndex,s,d,ReferenceIndex);
    
                Contrasts(h).B = ...
                    AUC(:,CognitionIndex,s,d,p);
    
                assert(isequal( ...
                    Contrasts(h).B-Contrasts(h).A, ...
                    ContrastDifferences(:, ...
                        CognitionIndex,s,d,c)));
    
                MetadataContrastIndex(h) = c;
    
                MetadataConfigurationIndex(h) = p;
    
                MetadataSessionIndex(h) = s;
    
                MetadataDirectionIndex(h) = d;
    
                MetadataName(h) = string(Name);
    
                MetadataComparison(h) = ...
                    string(ComparisonNames{c});
    
                MetadataContrastName(h) = ...
                    string(ContrastNames{c});
    
                MetadataReferenceQuantity(h) = ...
                    string(ConfigurationNames{ReferenceIndex});
    
                MetadataComparisonQuantity(h) = ...
                    string(ConfigurationNames{p});
    
                MetadataEffectUnits(h) = ...
                    string(ContrastUnits{c});
            end
        end
    end
    
    assert(h == NumHypotheses);
    
    ContrastMetadata = table( ...
        MetadataContrastIndex, ...
        MetadataConfigurationIndex, ...
        MetadataName, ...
        MetadataComparison, ...
        MetadataContrastName, ...
        MetadataSessionIndex, ...
        MetadataDirectionIndex, ...
        MetadataReferenceQuantity, ...
        MetadataComparisonQuantity, ...
        MetadataEffectUnits, ...
        'VariableNames',{ ...
            'ContrastIndex', ...
            'ConfigurationIndex', ...
            'Name', ...
            'Comparison', ...
            'ContrastName', ...
            'SessionIndex', ...
            'DirectionIndex', ...
            'ReferenceQuantity', ...
            'ComparisonQuantity', ...
            'EffectUnits'});
    
    
    
    %% 9. Perform statistical inference
    
    
    %% 9.1. Corrected resampled tests and Holm correction
    
    Tests = Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,Info,Alpha);
    
    
    %% 9.2. Cross-session reporting criteria
    
    CrossSessionFindings = ...
        Paper3_ComputeCrossSessionFindings( ...
            Tests,MinAbsDeltaAUC);
    
    
    
    %% 10. Construct historical behavioral summaries
    
    Summary = BuildBehavioralSummary( ...
        MeanAUC,MeanCurves, ...
        CurveSpearman,CurveMAD,CurveBias, ...
        ConfigurationNames,SessionNames,DirectionNames, ...
        KValues,CognitionIndex,ProcessingSpeedIndex);
    
    
    
    %% 11. Assemble analysis metadata
    
    Metadata = struct();
    
    Metadata.FormatVersion = 1;
    
    Metadata.Layer = 5;
    
    Metadata.LayerName = ...
        'Graph shift operators and diffusion embeddings';
    
    Metadata.PredictionMetric = 'R2';
    
    Metadata.PrimaryFactor = 'Cognition';
    
    Metadata.NumConfigurations = NumConfigurations;
    
    Metadata.NumScientificContrasts = NumContrasts;
    
    Metadata.NumHypotheses = NumHypotheses;
    
    Metadata.NumCrossSessionComparisons = ...
        NumContrasts*2;
    
    Metadata.IntegrationConvention = ...
        'Actual spectral fractions';
    
    Metadata.PredictionIntegrationPrecision = 'double';
    
    Metadata.AtlasScale = 3;
    
    Metadata.IsCortexOnly = true;
    
    Metadata.ReferencePropertyIndex = ...
        ReferencePropertyIndex;
    
    Metadata.ReferencePropertyName = ...
        ReferencePropertyName;
    
    Metadata.ReferenceConfiguration = ...
        ConfigurationFields{ReferenceIndex};
    
    Metadata.PairingVerified = true;
    
    Metadata.Alpha = Alpha;
    
    Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    
    
    %% 12. Assemble statistical results
    
    Stats = struct();
    
    Stats.Metadata = Metadata;
    
    Stats.ConfigurationFields = ConfigurationFields;
    
    Stats.ConfigurationNames = ConfigurationNames;
    
    Stats.ArchiveIdentifiers = ArchiveIdentifiers;
    
    Stats.ConfigurationMetadata = ConfigurationMetadata;
    
    Stats.ReferenceIndex = ReferenceIndex;
    
    Stats.ReferencePropertyIndex = ReferencePropertyIndex;
    
    Stats.ReferencePropertyName = ReferencePropertyName;
    
    Stats.GSONames = GSONames;
    
    Stats.AlphaLevels = AlphaLevels;
    
    Stats.EigenvalueOrders = EigenvalueOrders;
    
    Stats.ContrastIndices = ContrastIndices;
    
    Stats.NumRegions = NumRegions;
    
    Stats.FactorNames = FactorNames;
    
    Stats.SessionNames = SessionNames;
    
    Stats.DirectionNames = DirectionNames;
    
    Stats.SubjectIndices = SubjectIndices;
    
    Stats.KValues = KValues;
    
    Stats.SpectralFractions = SpectralFractions;
    
    Stats.ArchiveInfo = ArchiveInfo;
    
    Stats.AUC = AUC;
    
    Stats.MeanAUC = MeanAUC;
    
    Stats.MeanCurves = MeanCurves;
    
    Stats.ReferenceAUC = ReferenceAUC;
    
    Stats.ContrastDifferences = ContrastDifferences;
    
    Stats.ContrastEffectREST1 = ContrastEffectREST1;
    
    Stats.ContrastEffectREST2 = ContrastEffectREST2;
    
    Stats.ContrastSameSign = ContrastSameSign;
    
    Stats.CurveSpearman = CurveSpearman;
    
    Stats.CurvePearson = CurvePearson;
    
    Stats.CurveMAD = CurveMAD;
    
    Stats.CurveBias = CurveBias;
    
    Stats.RankingRho = RankingRho;
    
    Stats.ComparisonNames = ComparisonNames;
    
    Stats.ContrastNames = ContrastNames;
    
    Stats.ContrastUnits = ContrastUnits;
    
    Stats.ContrastMetadata = ContrastMetadata;
    
    Stats.Tests = Tests;
    
    Stats.CrossSessionFindings = CrossSessionFindings;
    
    Stats.Summary = Summary;
    
    Stats.Resampling = Info.CorrectionInfo;
    
    Stats.TestTrainRatio = mean( ...
        Info.NumTest./Info.NumTrain);
    
    Stats.CorrectionFactor = Info.Correction;
    
    Stats.Alpha = Alpha;
    
    Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    Stats.Notes = { ...
        ['Normalized AUC uses actual K/216 ' ...
         'spectral coordinates.'], ...
        ['Prediction arrays are converted to double ' ...
         'before integration and averaging.'], ...
        ['The normalized Laplacian is the reference ' ...
         'configuration.'], ...
        ['Diffusion alpha = 0 is retained as a ' ...
         'separate configuration.'], ...
        'Primary inference is restricted to Cognition.', ...
        ['Holm correction covers all 24 planned ' ...
         'hypotheses within Layer 5.'], ...
        ['Corrected resampled tests are approximate ' ...
         'for overlapping family-aware splits.'], ...
        ['Resampling correction uses realized ' ...
         'training and testing partition sizes.'], ...
        ['Cross-session reproducibility statistics ' ...
         'are descriptive.'], ...
        ['Both sessions use the same participants; ' ...
         'not independent replication.'], ...
        ['Individual confidence intervals are not ' ...
         'multiplicity-adjusted.'], ...
        ['Main-text retention requires significance, ' ...
         'consistent direction and the minimum ' ...
         'absolute effect in both sessions.'], ...
        ['Structural and functional similarity ' ...
         'summaries are computed separately.']};
end



%% Local functions

function Summary = BuildBehavioralSummary( ...
    MeanAUC,MeanCurves, ...
    CurveSpearman,CurveMAD,CurveBias, ...
    ConfigurationNames,SessionNames,DirectionNames, ...
    KValues,CognitionIndex,ProcessingSpeedIndex)
    % BUILDBEHAVIORALSUMMARY Reconstruct the historical
    % Layer 5 behavioral summary tables.
    %
    %   The historical configuration-direction-session
    %   row ordering and table variable names are
    %   preserved.
    
    NumConfigurations = numel(ConfigurationNames);
    
    NumCutoffs = numel(KValues);
    
    NumBehaviorRows = NumConfigurations*2*2;
    
    NumCrossSessionRows = NumConfigurations*2;
    
    CogProperty = strings(NumBehaviorRows,1);
    
    CogSession = strings(NumBehaviorRows,1);
    
    CogDirection = strings(NumBehaviorRows,1);
    
    CogAUC = nan(NumBehaviorRows,1);
    
    CogMaxR2 = nan(NumBehaviorRows,1);
    
    CogKAtMax = nan(NumBehaviorRows,1);
    
    PSProperty = strings(NumBehaviorRows,1);
    
    PSSession = strings(NumBehaviorRows,1);
    
    PSDirection = strings(NumBehaviorRows,1);
    
    PSMaxR2 = nan(NumBehaviorRows,1);
    
    PSKAtMax = nan(NumBehaviorRows,1);
    
    PSNumPositive = nan(NumBehaviorRows,1);
    
    PSFracPositive = nan(NumBehaviorRows,1);
    
    CrossProperty = strings(NumCrossSessionRows,1);
    
    CrossDirection = strings(NumCrossSessionRows,1);
    
    CrossSpearman = nan(NumCrossSessionRows,1);
    
    CrossMAD = nan(NumCrossSessionRows,1);
    
    CrossBias = nan(NumCrossSessionRows,1);
    
    i = 0;
    
    j = 0;
    
    for p = 1:NumConfigurations
    
        for d = 1:2
    
            for s = 1:2
    
                i = i+1;
    
                % Cognition summary.
    
                CogCurve = MeanCurves( ...
                    :,CognitionIndex,s,d,p);
    
                [Maximum,Index] = max(CogCurve);
    
                CogProperty(i) = ...
                    string(ConfigurationNames{p});
    
                CogSession(i) = string(SessionNames{s});
    
                CogDirection(i) = string(DirectionNames{d});
    
                CogAUC(i) = MeanAUC(CognitionIndex,s,d,p);
    
                CogMaxR2(i) = Maximum;
    
                CogKAtMax(i) = KValues(Index);
    
                % Processing Speed summary.
    
                PSCurve = MeanCurves( ...
                    :,ProcessingSpeedIndex,s,d,p);
    
                [Maximum,Index] = max(PSCurve);
    
                NumPositive = nnz(PSCurve > 0);
    
                PSProperty(i) = ...
                    string(ConfigurationNames{p});
    
                PSSession(i) = string(SessionNames{s});
    
                PSDirection(i) = string(DirectionNames{d});
    
                PSMaxR2(i) = Maximum;
    
                PSKAtMax(i) = KValues(Index);
    
                PSNumPositive(i) = NumPositive;
    
                PSFracPositive(i) = ...
                    NumPositive/NumCutoffs;
            end
    
            % Cross-session Cognition summary.
    
            j = j+1;
    
            CrossProperty(j) = ...
                string(ConfigurationNames{p});
    
            CrossDirection(j) = ...
                string(DirectionNames{d});
    
            CrossSpearman(j) = ...
                CurveSpearman(CognitionIndex,d,p);
    
            CrossMAD(j) = ...
                CurveMAD(CognitionIndex,d,p);
    
            CrossBias(j) = ...
                CurveBias(CognitionIndex,d,p);
        end
    end
    
    assert(i == NumBehaviorRows);
    
    assert(j == NumCrossSessionRows);
    
    Summary = struct();
    
    Summary.BehaviorCognition = table( ...
        CogProperty,CogSession,CogDirection, ...
        CogAUC,CogMaxR2,CogKAtMax, ...
        'VariableNames',{ ...
            'Property', ...
            'Session', ...
            'Direction', ...
            'AUC', ...
            'MaxR2', ...
            'KAtMax'});
    
    Summary.BehaviorProcessingSpeed = table( ...
        PSProperty,PSSession,PSDirection, ...
        PSMaxR2,PSKAtMax, ...
        PSNumPositive,PSFracPositive, ...
        'VariableNames',{ ...
            'Property', ...
            'Session', ...
            'Direction', ...
            'MaxR2', ...
            'KAtMax', ...
            'NumPositive', ...
            'FracPositive'});
    
    Summary.CrossSession = table( ...
        CrossProperty,CrossDirection, ...
        CrossSpearman,CrossMAD,CrossBias, ...
        'VariableNames',{ ...
            'Property', ...
            'Direction', ...
            'Spearman', ...
            'MAD', ...
            'Bias'});
end