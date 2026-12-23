function Stats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC,ExtensionArchives)
% Paper3_StatisticsLayer3
%
% Statistical analysis of individualized and
% population-level connectome harmonics.
%
% SYNTAX
%
%   Stats = Paper3_StatisticsLayer3(Archives)
%
%   Stats = Paper3_StatisticsLayer3( ...
%       Archives,Alpha,MinAbsDeltaAUC)
%
%   Stats = Paper3_StatisticsLayer3( ...
%       Archives,Alpha,MinAbsDeltaAUC, ...
%       ExtensionArchives)
%
% DESCRIPTION
%
%   Computes descriptive and inferential statistics
%   for Layer 3 of Paper 3.
%
%   Four core configurations are considered:
%
%       IND
%           Individualized harmonics.
%
%       POP_ALL
%           Population harmonics constructed using
%           AllEdges and AllValues.
%
%       POP_CONS
%           Population harmonics constructed using
%           ConsensusEdges and AllValues.
%
%       IND_SHUFFLED
%           Shuffled individualized harmonics,
%           realization 1.
%
%   Individualized harmonics derived from normalized
%   fiber density are the reference configuration.
%
%   Primary inference is restricted to Cognition.
%   Both population constructions are compared
%   against individualized harmonics in both
%   sessions and filtering directions.
%
%   The resulting eight hypotheses constitute one
%   Holm correction family.
%
%   Shuffled harmonics serve as a descriptive
%   control and are not included in primary inference.
%
% INPUTS
%
%   Archives
%       Four-element cell vector of loaded
%       prediction archives, ordered as follows:
%
%           1: Individualized NFD
%           2: AllEdges_AllValues
%           3: ConsensusEdges_AllValues
%           4: ShuffledIndividual_Realization01
%
%       Each archive must contain:
%
%           Results
%           PredOpts
%           Cfg
%
%   Alpha
%       Statistical significance threshold.
%
%       Default: 0.05.
%
%   MinAbsDeltaAUC
%       Minimum absolute paired AUC effect required
%       in both sessions for main-text reporting.
%
%       Default: 0.01.
%
%   ExtensionArchives
%       Optional cell vector containing additional
%       population constructions or shuffled
%       realizations.
%
%       Supported extensions:
%
%           AllEdges_NonZeroValues
%           ConsensusEdges_NonZeroValues
%           Shuffled realizations greater than 1
%
%       Extensions are identified by their stored
%       metadata rather than their input ordering.
%
%       Default: empty cell array.
%
% OUTPUTS
%
%   Stats
%       Scalar structure containing:
%
%       Metadata
%           Analysis identity and conventions.
%
%       AUC
%           Split-specific normalized AUC.
%
%           Dimensions:
%           Split x Factor x Session x Direction
%           x Configuration
%
%       MeanAUC
%           Mean normalized AUC across splits.
%
%           Dimensions:
%           Factor x Session x Direction
%           x Configuration
%
%       MeanCurves
%           Mean prediction curves across splits.
%
%           Dimensions:
%           Cutoff x Factor x Session x Direction
%           x Configuration
%
%       ContrastDifferences
%           Split-specific paired AUC differences
%           for the two primary scientific contrasts.
%
%           Dimensions:
%           Split x Factor x Session x Direction
%           x Contrast
%
%       Tests
%           Complete primary statistical family,
%           including Holm-adjusted probabilities.
%
%       CrossSessionFindings
%           Matched REST1 and REST2 findings and
%           main-text reporting decisions.
%
%       CurveSpearman
%       CurvePearson
%       CurveMAD
%       CurveBias
%           Descriptive cross-session agreement.
%
%           Dimensions:
%           Factor x Direction x Configuration
%
%       RankingRho
%           Cross-session Spearman correlation
%           between rankings of the four core
%           configurations.
%
%           Dimensions:
%           Factor x Direction
%
%       ContrastEffectREST1
%       ContrastEffectREST2
%       ContrastSameSign
%           Descriptive cross-session agreement
%           of the two primary contrasts.
%
%           Dimensions:
%           Factor x Direction x Contrast
%
%       Summary
%           Historical behavioral summary tables.
%
%       Extensions
%           Separate descriptive results for any
%           additional prediction archives.
%
%       Additional fields describe configuration
%       identity, participants, spectral support,
%       resampling correction and reporting criteria.
%
% NOTES
%
%   - AUC is computed from raw prediction R2.
%
%   - Prediction curves are converted to double
%     precision before integration and averaging,
%     following the historical Layer 3 convention.
%
%   - AUC integration uses actual K/R spacing,
%     including the final one-harmonic interval.
%
%   - All eight primary hypotheses are corrected
%     before effect magnitude is considered.
%
%   - The realized resampling correction is always
%     computed from the verified prediction splits.
%
%   - Shuffled donor assignments are verified to
%     constitute within-partition derangements.
%
%   - Optional extensions cannot modify the core
%     descriptive or inferential statistics.
%
%   - Cross-session agreement does not establish
%     independent-cohort replication.
%
%   - Structural and functional similarity
%     summaries are handled separately.
%
%   - No files are loaded, saved or modified by
%     this function.
%
% DEPENDENCIES
%
%   Paper3_ValidateStatisticalInputs
%   Paper3_ComputeContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%   GSPTB_ComputeNormalizedAUC
%
%   Statistics and Machine Learning Toolbox:
%       corr
%
% SEE ALSO
%
%   Script_Layer3,
%   Script_Statistics,
%   Paper3_StatisticsLayer2,
%   Paper3_StatisticsLayer4.



%% 1. Input validation

narginchk(1,4);

if nargin < 2 || isempty(Alpha)

    Alpha = 0.05;
end

if nargin < 3 || isempty(MinAbsDeltaAUC)

    MinAbsDeltaAUC = 0.01;
end

if nargin < 4 || isempty(ExtensionArchives)

    ExtensionArchives = {};
end

validateattributes(Alpha,{'numeric'}, ...
    {'real','finite','scalar','>',0,'<',1});

validateattributes(MinAbsDeltaAUC,{'numeric'}, ...
    {'real','finite','scalar','nonnegative'});

Alpha = double(Alpha);

MinAbsDeltaAUC = double(MinAbsDeltaAUC);

assert(iscell(Archives) && ...
    isvector(Archives) && numel(Archives) == 4, ...
    'Archives must be a four-element cell vector.');

assert(iscell(ExtensionArchives) && ...
    (isempty(ExtensionArchives) || ...
    isvector(ExtensionArchives)), ...
    'ExtensionArchives must be a cell vector.');

Archives = reshape(Archives,1,[]);

ExtensionArchives = reshape(ExtensionArchives,1,[]);



%% 2. Define analysis conventions

NumConfigurations = 4;

NumSessions = 2;

NumDirections = 2;

ConfigurationFields = { ...
    'IND', ...
    'POP_ALL', ...
    'POP_CONS', ...
    'IND_SHUFFLED'};

ConfigurationNames = { ...
    'Individualized', ...
    'AllEdges_AllValues', ...
    'ConsensusEdges_AllValues', ...
    'ShuffledIndividual_Realization01'};

ConstructionNames = { ...
    'Individualized harmonics', ...
    'Population AllEdges', ...
    'Population ConsensusEdges', ...
    'Shuffled individualized harmonics'};

PopulationNames = { ...
    'AllEdges_AllValues', ...
    'AllEdges_NonZeroValues', ...
    'ConsensusEdges_AllValues', ...
    'ConsensusEdges_NonZeroValues'};

BaselineIndex = 1;

ContrastIndices = [2,3];

ContrastNames = { ...
    'Population AllEdges vs Individual', ...
    'Population Consensus vs Individual'};

ComparisonNames = { ...
    'POP_ALL_minus_IND'; ...
    'POP_CONS_minus_IND'};

NumScientificContrasts = numel(ContrastIndices);

NumHypotheses = NumScientificContrasts* ...
    NumSessions*NumDirections;

ExpectedScale = 3;

ExpectedCortexOnly = true;

NumRegions = 216;

ExpectedRegionIndices = [1:108,136:243]';

KValues = [5:2:215,216]';

NumCutoffs = numel(KValues);

SpectralFractions = KValues/NumRegions;

ReferencePropertyIndex = 3;

NumDistanceBins = 20;

SeedBase = 271828;



%% 3. Validate core prediction archives

Reference = Archives{BaselineIndex};

Info = Paper3_ValidateStatisticalInputs(Reference);

NumSplits = Info.NumSplits;

NumSubjects = Info.NumSubjects;

FactorNames = Info.FactorNames;

NumFactors = numel(FactorNames);

SessionNames = Info.SessionNames;

DirectionNames = Info.DirectionNames;

CognitionIndex = Info.CognitionIndex;

NormalizedFactorNames = regexprep( ...
    string(FactorNames),'[^a-zA-Z]','');

ProcessingSpeedIndex = find(strcmpi( ...
    NormalizedFactorNames,'ProcessingSpeed'));

assert(isscalar(ProcessingSpeedIndex), ...
    'Processing Speed factor not uniquely identified.');

ArchiveInfo = cell(1,NumConfigurations);

for p = 1:NumConfigurations

    Current = Archives{p};


    %% 3.1. Verify participant and split pairing

    if p == BaselineIndex

        CurrentInfo = Info.ArchiveA;

    else

        PairInfo = Paper3_ValidateStatisticalInputs( ...
            Reference,Current);

        assert(PairInfo.PairingVerified, ...
            'Prediction archive pairing was not verified.');

        CurrentInfo = PairInfo.ArchiveB;
    end


    %% 3.2. Verify common atlas and spectral support

    ValidateCommonSupport( ...
        Current,CurrentInfo, ...
        ExpectedScale,ExpectedCortexOnly, ...
        NumRegions,ExpectedRegionIndices, ...
        KValues,SpectralFractions);


    %% 3.3. Verify configuration identity

    switch p

        case 1

            ValidateIndividualized( ...
                Current.Results,ReferencePropertyIndex);

            CurrentInfo.BasisType = 'Individualized';

            CurrentInfo.PropertyIndex = ...
                ReferencePropertyIndex;

        case {2,3}

            if p == 2

                Method = 1;

            else

                Method = 3;
            end

            ValidatePopulation( ...
                Current.Results,Method, ...
                PopulationNames{Method}, ...
                ReferencePropertyIndex,NumDistanceBins);

            CurrentInfo.BasisType = ...
                Current.Results.BasisType;

            CurrentInfo.PopulationMethod = Method;

            CurrentInfo.PopulationName = ...
                PopulationNames{Method};

            CurrentInfo.PropertyIndex = ...
                ReferencePropertyIndex;

            CurrentInfo.NumDistanceBins = ...
                NumDistanceBins;

        case 4

            ValidateShuffledIdentity( ...
                Current.Results,1,SeedBase);

            CurrentInfo.BasisType = ...
                Current.Results.BasisType;

            CurrentInfo.Realization = 1;

            CurrentInfo.SeedBase = SeedBase;
    end


    %% 3.4. Retain validated archive metadata

    CurrentInfo.ConfigurationField = ...
        ConfigurationFields{p};

    CurrentInfo.ConfigurationName = ...
        ConfigurationNames{p};

    ArchiveInfo{p} = CurrentInfo;
end



%% 4. Verify shuffled donor assignments

DonorVerification = ValidateShuffledDonors( ...
    Archives{4}.Results, ...
    Reference.PredOpts.Splits, ...
    NumSubjects,NumSplits);

ArchiveInfo{4}.DonorVerification = ...
    DonorVerification;



%% 5. Compute AUC and mean prediction curves

AUC = nan( ...
    NumSplits,NumFactors,NumSessions, ...
    NumDirections,NumConfigurations);

MeanCurves = nan( ...
    NumCutoffs,NumFactors,NumSessions, ...
    NumDirections,NumConfigurations);

for p = 1:NumConfigurations

    [CurrentAUC,CurrentCurves] = ...
        ComputePredictionSummaries( ...
            Archives{p}.Results.R2, ...
            SpectralFractions, ...
            NumSplits,NumFactors);

    AUC(:,:,:,:,p) = CurrentAUC;

    MeanCurves(:,:,:,:,p) = CurrentCurves;
end

MeanAUC = reshape(mean(AUC,1), ...
    NumFactors,NumSessions, ...
    NumDirections,NumConfigurations);



%% 6. Descriptive cross-session agreement

[CurveSpearman,CurvePearson,CurveMAD,CurveBias] = ...
    ComputeAgreement( ...
        MeanCurves,SpectralFractions, ...
        NumFactors,NumConfigurations);



%% 7. Cross-session configuration-ranking agreement

% Rankings are restricted to the four historical
% configurations, irrespective of any extensions.

RankingRho = nan(NumFactors,NumDirections);

for b = 1:NumFactors

    for d = 1:NumDirections

        A = reshape(MeanAUC(b,1,d,:),[],1);

        B = reshape(MeanAUC(b,2,d,:),[],1);

        if all(A == A(1)) || all(B == B(1))

            RankingRho(b,d) = NaN;

        else

            RankingRho(b,d) = ...
                corr(A,B,'Type','Spearman');
        end
    end
end



%% 8. Primary statistical contrasts


%% 8.1. Split-specific descriptive differences

ContrastDifferences = nan( ...
    NumSplits,NumFactors,NumSessions, ...
    NumDirections,NumScientificContrasts);

for c = 1:NumScientificContrasts

    p = ContrastIndices(c);

    ContrastDifferences(:,:,:,:,c) = ...
        AUC(:,:,:,:,p)-AUC(:,:,:,:,BaselineIndex);
end


%% 8.2. Construct primary Cognition hypotheses

ContrastTemplate = struct( ...
    'Name','', ...
    'Comparison','', ...
    'Session','', ...
    'Direction','', ...
    'X',[], ...
    'A',[], ...
    'B',[]);

Contrasts = repmat( ...
    ContrastTemplate,NumHypotheses,1);

ContrastIndex = zeros(NumHypotheses,1);

ConfigurationA = zeros(NumHypotheses,1);

ConfigurationB = zeros(NumHypotheses,1);

ConfigurationFieldA = strings(NumHypotheses,1);

ConfigurationFieldB = strings(NumHypotheses,1);

SessionIndex = zeros(NumHypotheses,1);

DirectionIndex = zeros(NumHypotheses,1);

Row = 0;

for d = 1:NumDirections

    for s = 1:NumSessions

        for c = 1:NumScientificContrasts

            p = ContrastIndices(c);

            Row = Row+1;

            A = double( ...
                Archives{BaselineIndex}.Results.R2( ...
                :,:,CognitionIndex,s,d));

            B = double(Archives{p}.Results.R2( ...
                :,:,CognitionIndex,s,d));

            Comparison = ComparisonNames{c};

            Contrasts(Row) = MakeContrast( ...
                Comparison,SessionNames{s}, ...
                DirectionNames{d}, ...
                SpectralFractions,A,B);

            ContrastIndex(Row) = c;

            ConfigurationA(Row) = BaselineIndex;

            ConfigurationB(Row) = p;

            ConfigurationFieldA(Row) = ...
                string(ConfigurationFields{BaselineIndex});

            ConfigurationFieldB(Row) = ...
                string(ConfigurationFields{p});

            SessionIndex(Row) = s;

            DirectionIndex(Row) = d;
        end
    end
end

assert(Row == NumHypotheses && Row == 8, ...
    'Expected exactly eight primary hypotheses.');



%% 9. Inferential statistics and reporting

Tests = Paper3_ComputeContrastStatistics( ...
    Contrasts,Info,Alpha);

CrossSessionFindings = ...
    Paper3_ComputeCrossSessionFindings( ...
        Tests,MinAbsDeltaAUC);

assert(Tests.NumContrasts == 8);

assert(numel(CrossSessionFindings) == 4);

ContrastMetadata = table( ...
    ContrastIndex, ...
    string({Contrasts.Name})', ...
    string({Contrasts.Comparison})', ...
    ConfigurationA,ConfigurationB, ...
    ConfigurationFieldA,ConfigurationFieldB, ...
    SessionIndex,DirectionIndex, ...
    'VariableNames',{ ...
        'ContrastIndex', ...
        'Name', ...
        'Comparison', ...
        'ConfigurationA', ...
        'ConfigurationB', ...
        'ConfigurationFieldA', ...
        'ConfigurationFieldB', ...
        'SessionIndex', ...
        'DirectionIndex'});



%% 10. Descriptive contrast agreement

% Retain the historical descriptive contrast
% agreement for all four behavioral factors.

ContrastEffectREST1 = reshape( ...
    mean(ContrastDifferences(:,:,1,:,:),1), ...
    NumFactors,NumDirections,NumScientificContrasts);

ContrastEffectREST2 = reshape( ...
    mean(ContrastDifferences(:,:,2,:,:),1), ...
    NumFactors,NumDirections,NumScientificContrasts);

ContrastSameSign = ...
    sign(ContrastEffectREST1) == ...
    sign(ContrastEffectREST2) & ...
    ContrastEffectREST1 ~= 0;



%% 11. Historical behavioral summary tables

Summary = MakeBehavioralSummary( ...
    MeanCurves,MeanAUC,KValues, ...
    CurveSpearman,CurveMAD,CurveBias, ...
    CognitionIndex,ProcessingSpeedIndex, ...
    ConfigurationFields);



%% 12. Optional descriptive extensions

ExtensionTemplate = struct( ...
    'ConfigurationName','', ...
    'BasisType','', ...
    'PopulationMethod',[], ...
    'Realization',[], ...
    'ArchiveInfo',[], ...
    'DonorVerification',[], ...
    'AUC',[], ...
    'MeanAUC',[], ...
    'MeanCurves',[], ...
    'MeanEffectVsIndividual',[], ...
    'CurveSpearman',[], ...
    'CurvePearson',[], ...
    'CurveMAD',[], ...
    'CurveBias',[], ...
    'Summary',[]);

NumExtensions = numel(ExtensionArchives);

Extensions = repmat( ...
    ExtensionTemplate,NumExtensions,1);

SeenNames = ConfigurationNames(:);


%% 12.1. Validate and summarize each extension

for e = 1:NumExtensions

    Current = ExtensionArchives{e};

    PairInfo = Paper3_ValidateStatisticalInputs( ...
        Reference,Current);

    assert(PairInfo.PairingVerified, ...
        'Extension archive pairing was not verified.');

    CurrentInfo = PairInfo.ArchiveB;

    ValidateCommonSupport( ...
        Current,CurrentInfo, ...
        ExpectedScale,ExpectedCortexOnly, ...
        NumRegions,ExpectedRegionIndices, ...
        KValues,SpectralFractions);

    Q = Current.Results;

    assert(isfield(Q,'BasisType'), ...
        'Missing extension basis type.');

    CurrentExtension = ExtensionTemplate;

    switch Q.BasisType

        case 'PopulationFromOuterTraining'

            assert(isfield(Q,'PopulationMethod'), ...
                'Missing extension population method.');

            Method = Q.PopulationMethod;

            assert(isscalar(Method) && ...
                ismember(Method,[2,4]), ...
                ['Extension population method must ' ...
                 'be 2 or 4.']);

            Name = PopulationNames{Method};

            ValidatePopulation( ...
                Q,Method,Name, ...
                ReferencePropertyIndex,NumDistanceBins);

            CurrentExtension.PopulationMethod = Method;

            CurrentInfo.PopulationMethod = Method;

            CurrentInfo.PopulationName = Name;

            CurrentInfo.PropertyIndex = ...
                ReferencePropertyIndex;

            CurrentInfo.NumDistanceBins = ...
                NumDistanceBins;

        case 'ShuffledIndividualWithinOuterPartition'

            assert(isfield(Q,'Realization'), ...
                'Missing shuffled realization index.');

            Realization = Q.Realization;

            validateattributes(Realization,{'numeric'}, ...
                {'real','finite','scalar','integer','>',1});

            ValidateShuffledIdentity( ...
                Q,Realization,SeedBase);

            Name = sprintf( ...
                'ShuffledIndividual_Realization%02d', ...
                Realization);

            CurrentExtension.Realization = Realization;

            CurrentExtension.DonorVerification = ...
                ValidateShuffledDonors( ...
                    Q,Reference.PredOpts.Splits, ...
                    NumSubjects,NumSplits);

            CurrentInfo.Realization = Realization;

            CurrentInfo.SeedBase = SeedBase;

        otherwise

            error('Unsupported extension basis type.');
    end

    assert(~any(strcmp(SeenNames,Name)), ...
        'Duplicated extension configuration: %s.',Name);

    SeenNames{end+1,1} = Name;

    CurrentInfo.ConfigurationName = Name;

    CurrentInfo.BasisType = Q.BasisType;

    CurrentExtension.ConfigurationName = Name;

    CurrentExtension.BasisType = Q.BasisType;

    CurrentExtension.ArchiveInfo = CurrentInfo;


    %% 12.2. Descriptive prediction statistics

    [CurrentAUC,CurrentCurves] = ...
        ComputePredictionSummaries( ...
            Q.R2,SpectralFractions, ...
            NumSplits,NumFactors);

    CurrentMeanAUC = reshape( ...
        mean(CurrentAUC,1),NumFactors,2,2);

    CurrentExtension.AUC = CurrentAUC;

    CurrentExtension.MeanAUC = CurrentMeanAUC;

    CurrentExtension.MeanCurves = CurrentCurves;

    CurrentExtension.MeanEffectVsIndividual = ...
        reshape(mean( ...
            CurrentAUC-AUC(:,:,:,:,BaselineIndex),1), ...
            NumFactors,2,2);


    %% 12.3. Descriptive cross-session agreement

    [Rho,Pearson,MAD,Bias] = ComputeAgreement( ...
        CurrentCurves,SpectralFractions,NumFactors,1);

    CurrentExtension.CurveSpearman = Rho;

    CurrentExtension.CurvePearson = Pearson;

    CurrentExtension.CurveMAD = MAD;

    CurrentExtension.CurveBias = Bias;


    %% 12.4. Behavioral summary tables

    CurrentExtension.Summary = ...
        MakeBehavioralSummary( ...
            CurrentCurves,CurrentMeanAUC,KValues, ...
            Rho,MAD,Bias, ...
            CognitionIndex,ProcessingSpeedIndex, ...
            {Name});

    Extensions(e) = CurrentExtension;
end


%% 12.5. Canonical extension ordering

% Make the extension output independent of the
% order in which archives were supplied.
%
% Population extensions precede shuffled
% extensions. Within each type, use the numeric
% method or realization index.

if NumExtensions > 0

    SortKeys = zeros(NumExtensions,2);

    for e = 1:NumExtensions

        if ~isempty(Extensions(e).PopulationMethod)

            SortKeys(e,:) = ...
                [1,Extensions(e).PopulationMethod];

        else

            SortKeys(e,:) = ...
                [2,Extensions(e).Realization];
        end
    end

    [~,Order] = sortrows(SortKeys,[1,2]);

    Extensions = Extensions(Order);
end



%% 13. Assemble statistical outputs

Metadata = struct();

Metadata.FormatVersion = 1;

Metadata.Layer = 3;

Metadata.LayerName = ...
    'Individualized and population harmonics';

Metadata.PredictionMetric = 'R2';

Metadata.PrimaryFactor = 'Cognition';

Metadata.NumCoreConfigurations = ...
    NumConfigurations;

Metadata.NumExtensions = NumExtensions;

Metadata.NumScientificContrasts = ...
    NumScientificContrasts;

Metadata.NumHypotheses = NumHypotheses;

Metadata.NumCrossSessionComparisons = 4;

Metadata.IntegrationConvention = ...
    'Actual spectral fractions';

Metadata.IntegrationPrecision = 'double';

Metadata.AtlasScale = ExpectedScale;

Metadata.IsCortexOnly = ExpectedCortexOnly;

Metadata.ReferencePropertyIndex = ...
    ReferencePropertyIndex;

Metadata.ReferenceConfiguration = ...
    ConfigurationFields{BaselineIndex};

Metadata.PairingVerified = true;

Metadata.ShuffledDonorsVerified = true;

Metadata.Alpha = Alpha;

Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;

Stats = struct();

Stats.Metadata = Metadata;

Stats.ConfigurationFields = ConfigurationFields;

Stats.ConfigurationNames = ConfigurationNames;

Stats.ConstructionNames = ConstructionNames;

Stats.BaselineIndex = BaselineIndex;

Stats.BaselineConfiguration = ...
    ConfigurationFields{BaselineIndex};

Stats.ContrastIndices = ContrastIndices;

Stats.ContrastNames = ContrastNames;

Stats.ComparisonNames = ComparisonNames;

Stats.NumRegions = NumRegions;

Stats.FactorNames = FactorNames;

Stats.SessionNames = SessionNames;

Stats.DirectionNames = DirectionNames;

Stats.SubjectIndices = Info.SubjectIndices;

Stats.KValues = KValues;

Stats.SpectralFractions = SpectralFractions;

Stats.ArchiveInfo = ArchiveInfo;

Stats.DonorVerification = DonorVerification;

Stats.AUC = AUC;

Stats.MeanAUC = MeanAUC;

Stats.MeanCurves = MeanCurves;

Stats.ContrastDifferences = ContrastDifferences;

Stats.CurveSpearman = CurveSpearman;

Stats.CurvePearson = CurvePearson;

Stats.CurveMAD = CurveMAD;

Stats.CurveBias = CurveBias;

Stats.RankingRho = RankingRho;

Stats.ContrastEffectREST1 = ContrastEffectREST1;

Stats.ContrastEffectREST2 = ContrastEffectREST2;

Stats.ContrastSameSign = ContrastSameSign;

Stats.ContrastMetadata = ContrastMetadata;

Stats.Tests = Tests;

Stats.CrossSessionFindings = CrossSessionFindings;

Stats.Summary = Summary;

Stats.Extensions = Extensions;

Stats.Resampling = Info.CorrectionInfo;

Stats.TestTrainRatio = ...
    Info.NumTest(:)./Info.NumTrain(:);

Stats.CorrectionFactor = Info.Correction;

Stats.Alpha = Alpha;

Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;

Stats.Notes = { ...
    ['AUC integrates over actual spectral ' ...
     'fractions K/R.']; ...
    ['Prediction curves are converted to double ' ...
     'precision before integration and averaging.']; ...
    ['Individualized normalized fiber density ' ...
     'harmonics constitute the reference.']; ...
    ['Primary inference comprises eight Cognition ' ...
     'hypotheses in one Holm correction family.']; ...
    ['Shuffled harmonics serve as a descriptive ' ...
     'control and are excluded from inference.']; ...
    ['Optional extensions are excluded from core ' ...
     'ranking and inferential analyses.']; ...
    ['The resampling correction uses realized ' ...
     'prediction partition sizes.']; ...
    ['Corrected resampled t-tests are approximate ' ...
     'for overlapping family-aware partitions.']; ...
    ['Individual confidence intervals are not ' ...
     'multiplicity-adjusted.']; ...
    ['Main-text reporting requires significance, ' ...
     'matching nonzero signs and sufficient ' ...
     'absolute effect magnitude in both sessions.']; ...
    ['Cross-session agreement is descriptive ' ...
     'and does not establish external replication.']; ...
    ['Structure-function similarity summaries ' ...
     'are handled separately.']};
end



%% Local functions

function ValidateCommonSupport( ...
    Archive,I,ExpectedScale,ExpectedCortexOnly, ...
    NumRegions,ExpectedRegionIndices, ...
    KValues,SpectralFractions)
% Verify atlas identity, spectral support and
% finite prediction values.

    assert(I.Scale == ExpectedScale, ...
        'Expected Lausanne 2018 Scale 3.');

    assert(I.IsCortexOnly == ExpectedCortexOnly, ...
        'Expected cortex-only atlas coverage.');

    assert(I.NumRegions == NumRegions, ...
        'Expected 216 cortical regions.');

    assert(isequal( ...
        double(I.RegionIndices(:)), ...
        ExpectedRegionIndices), ...
        'Incorrect cortical region selection or ordering.');

    assert(I.NumConfigurations == 1, ...
        'Expected one prediction configuration.');

    assert(I.NumCutoffs == numel(KValues), ...
        'Expected 107 spectral cutoffs.');

    assert(isequal( ...
        double(I.KValues(:)),KValues), ...
        'Incorrect Layer 3 spectral cutoffs.');

    assert(max(abs( ...
        I.ActualSpectralFractions(:) ...
        -SpectralFractions)) <= 1e-12, ...
        'Incorrect realized spectral fractions.');

    assert(all(isfinite(Archive.Results.R2(:))), ...
        'Nonfinite Layer 3 R2.');
end



function ValidateIndividualized(Q,PropertyIndex)
% Verify the individualized NFD reference archive.

    assert(isfield(Q,'PropertyIndex'), ...
        'Missing reference structural property index.');

    assert(isfield(Q,'PropertyName'), ...
        'Missing reference structural property name.');

    assert(isequal(Q.PropertyIndex,PropertyIndex), ...
        'Incorrect reference structural property index.');

    assert(strcmp( ...
        Q.PropertyName,'NormalizedFiberDensity'), ...
        'Expected individualized NFD reference.');

    assert(~isfield(Q,'BasisType'), ...
        'Expected Layer 2 individualized archive.');
end



function ValidatePopulation( ...
    Q,Method,Name,PropertyIndex,NumDistanceBins)
% Verify population construction identity.

    RequiredFields = { ...
        'BasisType', ...
        'PopulationMethod', ...
        'PopulationName', ...
        'PropertyIndex', ...
        'NumDistanceBins'};

    for f = 1:numel(RequiredFields)

        assert(isfield(Q,RequiredFields{f}), ...
            'Missing population metadata: %s.', ...
            RequiredFields{f});
    end

    assert(strcmp( ...
        Q.BasisType,'PopulationFromOuterTraining'), ...
        'Incorrect population basis type.');

    assert(isequal(Q.PopulationMethod,Method), ...
        'Incorrect population construction method.');

    assert(strcmp(Q.PopulationName,Name), ...
        'Incorrect population construction name.');

    assert(isequal(Q.PropertyIndex,PropertyIndex), ...
        'Incorrect population structural property.');

    assert(isequal(Q.NumDistanceBins,NumDistanceBins), ...
        'Incorrect number of population distance bins.');
end



function ValidateShuffledIdentity(Q,Realization,SeedBase)
% Verify shuffled construction identity.

    RequiredFields = { ...
        'BasisType', ...
        'Realization', ...
        'SeedBase', ...
        'DonorIndex'};

    for f = 1:numel(RequiredFields)

        assert(isfield(Q,RequiredFields{f}), ...
            'Missing shuffled metadata: %s.', ...
            RequiredFields{f});
    end

    assert(strcmp( ...
        Q.BasisType, ...
        'ShuffledIndividualWithinOuterPartition'), ...
        'Incorrect shuffled basis type.');

    assert(isequal(Q.Realization,Realization), ...
        'Incorrect shuffled realization index.');

    assert(isequal(Q.SeedBase,SeedBase), ...
        'Incorrect shuffled seed base.');
end



function Verification = ValidateShuffledDonors( ...
    Q,Splits,NumSubjects,NumSplits)
% Verify that stored donor assignments constitute
% derangements within each outer partition.
%
% DonorIndex contains participant positions,
% rather than original HCP subject identifiers.
%
% This function verifies assignment validity.
% It does not regenerate the random assignments
% from their stored seeds.

    DonorIndex = Q.DonorIndex;

    validateattributes(DonorIndex,{'numeric'}, ...
        {'real','finite','integer','positive', ...
         '<=',NumSubjects});

    assert(isequal( ...
        size(DonorIndex),[NumSubjects,NumSplits]), ...
        'Incorrect shuffled donor dimensions.');

    DonorIndex = double(DonorIndex);

    ParticipantPositions = (1:NumSubjects)';

    NumAssignments = 0;

    NumTrainingAssignments = 0;

    NumTestingAssignments = 0;

    for m = 1:NumSplits

        Donor = DonorIndex(:,m);

        Train = Splits.tt{m};

        Test = Splits.leftout{m};

        if islogical(Train)

            Train = find(Train);
        end

        if islogical(Test)

            Test = find(Test);
        end

        Train = double(Train(:));

        Test = double(Test(:));

        assert(all(Donor ~= ParticipantPositions), ...
            'Self-donor assignment in outer split %d.',m);

        assert(isequal( ...
            sort(Donor),ParticipantPositions), ...
            'Donor assignments are not a permutation.');

        assert(isequal( ...
            sort(Donor(Train)),sort(Train)), ...
            ['Invalid training donor permutation ' ...
             'in outer split %d.'],m);

        assert(isequal( ...
            sort(Donor(Test)),sort(Test)), ...
            ['Invalid testing donor permutation ' ...
             'in outer split %d.'],m);

        NumAssignments = ...
            NumAssignments+numel(Donor);

        NumTrainingAssignments = ...
            NumTrainingAssignments+numel(Train);

        NumTestingAssignments = ...
            NumTestingAssignments+numel(Test);
    end

    Verification = struct();

    Verification.Verified = true;

    Verification.NumSubjects = NumSubjects;

    Verification.NumSplits = NumSplits;

    Verification.NumAssignments = NumAssignments;

    Verification.NumTrainingAssignments = ...
        NumTrainingAssignments;

    Verification.NumTestingAssignments = ...
        NumTestingAssignments;

    Verification.NumSelfAssignments = 0;

    Verification.NumCrossPartitionAssignments = 0;

    Verification.NumVerifiedPermutations = ...
        2*NumSplits;
end



function [AUC,MeanCurves] = ComputePredictionSummaries( ...
    Y,SpectralFractions,NumSplits,NumFactors)
% Compute normalized AUC and mean prediction
% curves using the historical double-precision
% Layer 3 convention.

    Y = double(Y);

    NumCutoffs = numel(SpectralFractions);

    Integrated = GSPTB_ComputeNormalizedAUC( ...
        SpectralFractions,Y,1);

    AUC = reshape( ...
        Integrated,NumSplits,NumFactors,2,2);

    MeanCurves = reshape( ...
        mean(Y,2),NumCutoffs,NumFactors,2,2);
end



function [Spearman,Pearson,MAD,Bias] = ...
    ComputeAgreement( ...
        MeanCurves,X,NumFactors,NumConfigurations)
% Compute descriptive cross-session agreement
% for one or several prediction configurations.

    Dimensions = [NumFactors,2,NumConfigurations];

    Spearman = nan(Dimensions);

    Pearson = nan(Dimensions);

    MAD = nan(Dimensions);

    Bias = nan(Dimensions);

    for b = 1:NumFactors

        for d = 1:2

            for p = 1:NumConfigurations

                A = MeanCurves(:,b,1,d,p);

                B = MeanCurves(:,b,2,d,p);

                C = Paper3_ComputeCurveConsistency( ...
                    X,A,B);

                Spearman(b,d,p) = C.SpearmanRho;

                Pearson(b,d,p) = C.PearsonR;

                MAD(b,d,p) = C.MeanAbsoluteDifference;

                Bias(b,d,p) = C.BiasREST2MinusREST1;
            end
        end
    end
end



function Contrast = MakeContrast( ...
    Comparison,Session,Direction,X,A,B)
% Construct one hypothesis for the shared
% statistical contrast engine.

    Contrast = struct();

    Contrast.Name = sprintf( ...
        '%s_%s_%s',Comparison,Session,Direction);

    Contrast.Comparison = Comparison;

    Contrast.Session = Session;

    Contrast.Direction = Direction;

    Contrast.X = X(:);

    Contrast.A = A;

    Contrast.B = B;
end



function Summary = MakeBehavioralSummary( ...
    MeanCurves,MeanAUC,KValues, ...
    CurveSpearman,CurveMAD,CurveBias, ...
    CognitionIndex,ProcessingSpeedIndex, ...
    ConfigurationLabels)
% Reproduce the historical Layer 3 behavioral
% summary tables.
%
% Preserve the historical construction-session-
% direction ordering of the behavioral rows.
%
% Normalized integration over K/R is equivalent
% to normalized integration over K.

    NumConfigurations = numel(ConfigurationLabels);

    NumCutoffs = numel(KValues);

    NumBehaviorRows = NumConfigurations*2*2;

    NumAgreementRows = NumConfigurations*2;

    CogRows = cell(NumBehaviorRows,6);

    PSRows = cell(NumBehaviorRows,7);

    ReproRows = cell(NumAgreementRows,5);

    BehaviorRow = 0;

    AgreementRow = 0;



    %% 1. Construct summary rows

    for p = 1:NumConfigurations

        Construction = ConfigurationLabels{p};

        for s = 1:2

            for d = 1:2

                BehaviorRow = BehaviorRow+1;


                %% 1.1. Cognition summary

                CogCurve = MeanCurves( ...
                    :,CognitionIndex,s,d,p);

                [MaxR2,IndexMax] = max(CogCurve);

                CogRows(BehaviorRow,:) = { ...
                    Construction,s,d, ...
                    MeanAUC(CognitionIndex,s,d,p), ...
                    MaxR2,KValues(IndexMax)};


                %% 1.2. Processing Speed summary

                PSCurve = MeanCurves( ...
                    :,ProcessingSpeedIndex,s,d,p);

                [MaxPS,IndexMax] = max(PSCurve);

                NumPositive = nnz(PSCurve > 0);

                PSRows(BehaviorRow,:) = { ...
                    Construction,s,d, ...
                    MaxPS,KValues(IndexMax), ...
                    NumPositive, ...
                    NumPositive/NumCutoffs};
            end
        end


        %% 1.3. Cross-session agreement

        for d = 1:2

            AgreementRow = AgreementRow+1;

            ReproRows(AgreementRow,:) = { ...
                Construction,d, ...
                CurveSpearman(CognitionIndex,d,p), ...
                CurveMAD(CognitionIndex,d,p), ...
                CurveBias(CognitionIndex,d,p)};
        end
    end

    assert(BehaviorRow == NumBehaviorRows);

    assert(AgreementRow == NumAgreementRows);



    %% 2. Assemble historical summary tables

    Summary = struct();

    Summary.BehaviorCognition = cell2table( ...
        CogRows,'VariableNames',{ ...
            'Construction', ...
            'Session', ...
            'Direction', ...
            'AUC', ...
            'MaxR2', ...
            'KAtMax'});

    Summary.BehaviorProcessingSpeed = cell2table( ...
        PSRows,'VariableNames',{ ...
            'Construction', ...
            'Session', ...
            'Direction', ...
            'MaxR2', ...
            'KAtMax', ...
            'NumPositive', ...
            'FracPositive'});

    Summary.CrossSession = cell2table( ...
        ReproRows,'VariableNames',{ ...
            'Construction', ...
            'Direction', ...
            'Spearman', ...
            'MAD', ...
            'Bias'});
end