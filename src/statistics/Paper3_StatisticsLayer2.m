function Stats = Paper3_StatisticsLayer2( ...
    Archives,Alpha,MinAbsDeltaAUC)
% Paper3_StatisticsLayer2
%
% Statistical analysis of the influence of
% structural edge weighting on behavioral
% prediction performance.
%
% SYNTAX
%
%   Stats = Paper3_StatisticsLayer2(Archives)
%
%   Stats = Paper3_StatisticsLayer2( ...
%       Archives,Alpha,MinAbsDeltaAUC)
%
% DESCRIPTION
%
%   Computes descriptive and inferential statistics
%   for Layer 2 of Paper 3.
%
%   Five structural edge-weighting properties are
%   considered:
%
%       Fiber count
%       Normalized fiber density
%       Median fiber length
%       Median fractional anisotropy
%       Median apparent diffusion coefficient
%
%   Normalized fiber density is the reference
%   configuration.
%
%   Primary inference is restricted to Cognition.
%   Each of the four alternative properties is
%   compared against the reference in both
%   acquisition sessions and filtering directions.
%
%   The resulting 16 hypotheses constitute one
%   Holm correction family.
%
% INPUTS
%
%   Archives
%       Five-element cell vector of loaded
%       prediction archives, ordered as follows:
%
%           1: FiberCount
%           2: NormalizedFiberDensity
%           3: MedianLength
%           4: MedianFA
%           5: MedianADC
%
%       Each archive must contain:
%
%           Results
%           PredOpts
%           Cfg
%
%       All archives must describe identical
%       participants, atlas regions, spectral
%       cutoffs and prediction partitions.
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
% OUTPUTS
%
%   Stats
%       Scalar structure containing:
%
%       Metadata
%           Analysis identity and conventions.
%
%       AUC
%           Split-specific normalized AUC values.
%
%           Dimensions:
%           Split x Factor x Session x Direction
%           x Property
%
%       MeanAUC
%           Mean normalized AUC across splits.
%
%           Dimensions:
%           Factor x Session x Direction
%           x Property
%
%       MeanCurves
%           Mean prediction curves across splits.
%
%           Dimensions:
%           Cutoff x Factor x Session x Direction
%           x Property
%
%       MeanPropertyEffects
%           Mean paired AUC effects relative to
%           normalized fiber density.
%
%           Dimensions:
%           Factor x Session x Direction
%           x Property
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
%       CurveSignedDifference
%           Descriptive cross-session agreement.
%
%           Dimensions:
%           Factor x Direction x Property
%
%       PropertyRankingRho
%           Cross-session Spearman correlation
%           between rankings of the five properties.
%
%           Dimensions:
%           Factor x Direction
%
%       Summary
%           Historical descriptive summary tables
%           for Cognition, Processing Speed, and
%           cross-session curve agreement.
%
%       Additional fields describe the structural
%       properties, participants, spectral support,
%       resampling correction, reporting thresholds
%       and archive metadata.
%
% NOTES
%
%   - AUC is computed from raw prediction R2,
%     rather than R2_Cova.
%
%   - AUC integration uses actual K/R spacing,
%     including the final one-harmonic interval.
%
%   - Integration is performed in the native
%     precision of the prediction arrays before
%     storage in double-precision output arrays.
%
%   - The migrated Layer 2 prediction archives
%     contain double-precision prediction arrays.
%
%   - The realized resampling correction replaces
%     the historical nominal test/train ratio.
%
%   - All 16 primary hypotheses are corrected
%     before effect magnitude is considered.
%
%   - Cross-session findings describe consistency
%     within the same participant cohort, rather
%     than independent-cohort replication.
%
%   - Nonfinite prediction values are rejected.
%     No implicit removal of spectral cutoffs or
%     prediction partitions is performed.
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
%   Script_Layer2,
%   Script_Statistics,
%   Paper3_StatisticsLayer1,
%   Paper3_StatisticsLayer3.



%% 1. Input validation

narginchk(1,3);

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

Alpha = double(Alpha);

MinAbsDeltaAUC = double(MinAbsDeltaAUC);

assert(iscell(Archives) && ...
    isvector(Archives) && numel(Archives) == 5, ...
    'Archives must be a five-element cell vector.');

Archives = reshape(Archives,1,[]);



%% 2. Define analysis conventions

NumProperties = 5;

NumSessions = 2;

NumDirections = 2;

PropertyIndices = [1,3,5,6,7];

ConfigurationNames = { ...
    'FiberCount', ...
    'NormalizedFiberDensity', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};

PropertyFields = { ...
    'FC', ...
    'NFD', ...
    'ML', ...
    'MFA', ...
    'MADC'};

PropertyNames = { ...
    'Fiber Counts', ...
    'Normalized Fiber Density', ...
    'Median Length', ...
    'Median FA', ...
    'Median ADC'};

BaselineIndex = 2;

ContrastIndices = [1,3,4,5];

ExpectedScale = 3;

ExpectedCortexOnly = true;

NumRegions = 216;

ExpectedRegionIndices = ...
    [1:108,136:243]';

KValues = [5:2:215,216]';

NumCutoffs = numel(KValues);

SpectralFractions = KValues/NumRegions;



%% 3. Validate prediction archives

Reference = Archives{BaselineIndex};

Info = Paper3_ValidateStatisticalInputs(Reference);

NumSplits = Info.NumSplits;

FactorNames = Info.FactorNames;

NumFactors = numel(FactorNames);

SessionNames = Info.SessionNames;

DirectionNames = Info.DirectionNames;

CognitionIndex = Info.CognitionIndex;

NormalizedFactorNames = regexprep( ...
    string(FactorNames),'[ _-]','');

ProcessingSpeedIndex = find(strcmpi( ...
    NormalizedFactorNames,'ProcessingSpeed'));

assert(isscalar(ProcessingSpeedIndex), ...
    'Processing Speed factor not uniquely identified.');

ArchiveInfo = cell(1,NumProperties);

for p = 1:NumProperties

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


    %% 3.2. Verify structural property identity

    assert(isfield(Current.Results,'PropertyIndex'), ...
        'Missing structural property index.');

    assert(isfield(Current.Results,'PropertyName'), ...
        'Missing structural property name.');

    assert(isequal( ...
        Current.Results.PropertyIndex, ...
        PropertyIndices(p)), ...
        'Incorrect structural property index at archive %d.',p);

    assert(strcmp( ...
        Current.Results.PropertyName, ...
        ConfigurationNames{p}), ...
        'Incorrect structural property name at archive %d.',p);


    %% 3.3. Verify atlas identity

    assert(CurrentInfo.Scale == ExpectedScale, ...
        'Expected Lausanne 2018 Scale 3.');

    assert(CurrentInfo.IsCortexOnly == ...
        ExpectedCortexOnly, ...
        'Expected cortex-only atlas coverage.');

    assert(CurrentInfo.NumRegions == NumRegions, ...
        'Expected 216 cortical regions.');

    assert(isequal( ...
        double(CurrentInfo.RegionIndices(:)), ...
        ExpectedRegionIndices), ...
        'Incorrect cortical region selection or ordering.');

    assert(CurrentInfo.NumConfigurations == 1, ...
        'Expected one prediction configuration.');


    %% 3.4. Verify spectral support

    assert(CurrentInfo.NumCutoffs == NumCutoffs, ...
        'Expected 107 spectral cutoffs.');

    assert(isequal( ...
        double(CurrentInfo.KValues(:)),KValues), ...
        'Incorrect Layer 2 spectral cutoffs.');

    assert(max(abs( ...
        CurrentInfo.ActualSpectralFractions(:) ...
        -SpectralFractions)) <= 1e-12, ...
        'Incorrect realized spectral fractions.');


    %% 3.5. Verify prediction results

    assert(all(isfinite(Current.Results.R2(:))), ...
        'Nonfinite R2 for property %s.', ...
        PropertyFields{p});

    assert(isa(Current.Results.R2,'double'), ...
        'Expected double-precision Layer 2 R2.');


    %% 3.6. Retain validated archive metadata

    CurrentInfo.PropertyIndex = PropertyIndices(p);

    CurrentInfo.PropertyName = ConfigurationNames{p};

    CurrentInfo.PropertyField = PropertyFields{p};

    ArchiveInfo{p} = CurrentInfo;
end



%% 4. Compute AUC and mean prediction curves

AUC = nan( ...
    NumSplits,NumFactors,NumSessions, ...
    NumDirections,NumProperties);

MeanCurves = nan( ...
    NumCutoffs,NumFactors,NumSessions, ...
    NumDirections,NumProperties);

for p = 1:NumProperties

    Y = Archives{p}.Results.R2;


    %% 4.1. Normalized AUC

    CurrentAUC = GSPTB_ComputeNormalizedAUC( ...
        SpectralFractions,Y,1);

    AUC(:,:,:,:,p) = reshape( ...
        CurrentAUC, ...
        NumSplits,NumFactors, ...
        NumSessions,NumDirections);


    %% 4.2. Mean prediction curves

    MeanCurves(:,:,:,:,p) = reshape( ...
        mean(Y,2), ...
        NumCutoffs,NumFactors, ...
        NumSessions,NumDirections);
end

MeanAUC = reshape(mean(AUC,1), ...
    NumFactors,NumSessions, ...
    NumDirections,NumProperties);



%% 5. Descriptive cross-session agreement

CurveDimensions = [ ...
    NumFactors,NumDirections,NumProperties];

CurveSpearman = nan(CurveDimensions);

CurvePearson = nan(CurveDimensions);

CurveMAD = nan(CurveDimensions);

CurveSignedDifference = nan(CurveDimensions);

for b = 1:NumFactors

    for d = 1:NumDirections

        for p = 1:NumProperties

            A = MeanCurves(:,b,1,d,p);

            B = MeanCurves(:,b,2,d,p);

            C = Paper3_ComputeCurveConsistency( ...
                SpectralFractions,A,B);

            CurveSpearman(b,d,p) = ...
                C.SpearmanRho;

            CurvePearson(b,d,p) = ...
                C.PearsonR;

            CurveMAD(b,d,p) = ...
                C.MeanAbsoluteDifference;

            CurveSignedDifference(b,d,p) = ...
                C.BiasREST2MinusREST1;
        end
    end
end



%% 6. Cross-session property-ranking agreement

PropertyRankingRho = nan( ...
    NumFactors,NumDirections);


for b = 1:NumFactors

    for d = 1:NumDirections

        A = reshape( ...
            MeanAUC(b,1,d,:),[],1);

        B = reshape( ...
            MeanAUC(b,2,d,:),[],1);

        if all(A == A(1)) || all(B == B(1))

            PropertyRankingRho(b,d) = NaN;

        else

            PropertyRankingRho(b,d) = ...
                corr(A,B,'Type','Spearman');
        end
    end
end



%% 7. Primary statistical contrasts

% Contrast orientation:
%
%   A: Normalized fiber density
%   B: Alternative structural property
%
% The paired effect is always B minus A.

NumScientificContrasts = numel(ContrastIndices);

NumHypotheses = NumScientificContrasts* ...
    NumSessions*NumDirections;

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

PropertyA = zeros(NumHypotheses,1);

PropertyB = zeros(NumHypotheses,1);

StructuralPropertyA = zeros(NumHypotheses,1);

StructuralPropertyB = zeros(NumHypotheses,1);

PropertyField = strings(NumHypotheses,1);

PropertyName = strings(NumHypotheses,1);

SessionIndex = zeros(NumHypotheses,1);

DirectionIndex = zeros(NumHypotheses,1);

ComparisonNames = cell(NumScientificContrasts,1);

Row = 0;

for d = 1:NumDirections

    for s = 1:NumSessions

        for c = 1:NumScientificContrasts

            p = ContrastIndices(c);

            Row = Row+1;

            Comparison = sprintf( ...
                '%s_minus_%s', ...
                PropertyFields{p}, ...
                PropertyFields{BaselineIndex});

            A = Archives{BaselineIndex}.Results.R2( ...
                :,:,CognitionIndex,s,d);

            B = Archives{p}.Results.R2( ...
                :,:,CognitionIndex,s,d);

            Contrasts(Row) = MakeContrast( ...
                Comparison,SessionNames{s}, ...
                DirectionNames{d}, ...
                SpectralFractions,A,B);

            ContrastIndex(Row) = c;

            PropertyA(Row) = BaselineIndex;

            PropertyB(Row) = p;

            StructuralPropertyA(Row) = ...
                PropertyIndices(BaselineIndex);

            StructuralPropertyB(Row) = ...
                PropertyIndices(p);

            PropertyField(Row) = ...
                string(PropertyFields{p});

            PropertyName(Row) = ...
                string(PropertyNames{p});

            SessionIndex(Row) = s;

            DirectionIndex(Row) = d;

            ComparisonNames{c} = Comparison;
        end
    end
end

assert(Row == NumHypotheses && Row == 16, ...
    'Expected exactly 16 primary hypotheses.');



%% 8. Inferential statistics and reporting

% All primary hypotheses are submitted together
% to the validated statistical engine.

Tests = Paper3_ComputeContrastStatistics( ...
    Contrasts,Info,Alpha);

CrossSessionFindings = ...
    Paper3_ComputeCrossSessionFindings( ...
        Tests,MinAbsDeltaAUC);

assert(Tests.NumContrasts == 16);

assert(numel(CrossSessionFindings) == 8);

% Retain explicit scientific contrast metadata
% separately from the shared statistical results.

ContrastMetadata = table( ...
    ContrastIndex, ...
    string({Contrasts.Name})', ...
    string({Contrasts.Comparison})', ...
    PropertyA,PropertyB, ...
    StructuralPropertyA,StructuralPropertyB, ...
    PropertyField,PropertyName, ...
    SessionIndex,DirectionIndex, ...
    'VariableNames',{ ...
        'ContrastIndex', ...
        'Name', ...
        'Comparison', ...
        'PropertyA', ...
        'PropertyB', ...
        'StructuralPropertyA', ...
        'StructuralPropertyB', ...
        'PropertyField', ...
        'PropertyName', ...
        'SessionIndex', ...
        'DirectionIndex'});



%% 9. Descriptive effects relative to NFD

% Preserve the historical paired subtraction
% before averaging across prediction partitions.

MeanPropertyEffects = reshape( ...
    mean(AUC-AUC(:,:,:,:,BaselineIndex),1), ...
    NumFactors,NumSessions, ...
    NumDirections,NumProperties);

ReferenceEffects = ...
    MeanPropertyEffects(:,:,:,BaselineIndex);

assert(all(ReferenceEffects(:) == 0), ...
    'Reference property effects must be zero.');



%% 10. Historical behavioral summary tables

Summary = MakeBehavioralSummary( ...
    MeanCurves,MeanAUC,KValues, ...
    CurveSpearman,CurveMAD, ...
    CurveSignedDifference, ...
    CognitionIndex,ProcessingSpeedIndex, ...
    PropertyFields);



%% 11. Assemble statistical outputs

Metadata = struct();

Metadata.FormatVersion = 1;

Metadata.Layer = 2;

Metadata.LayerName = 'Structural edge weighting';

Metadata.PredictionMetric = 'R2';

Metadata.PrimaryFactor = 'Cognition';

Metadata.NumScientificContrasts = ...
    NumScientificContrasts;

Metadata.NumHypotheses = NumHypotheses;

Metadata.NumCrossSessionComparisons = 8;

Metadata.IntegrationConvention = ...
    'Actual spectral fractions';

Metadata.AtlasScale = ExpectedScale;

Metadata.IsCortexOnly = ExpectedCortexOnly;

Metadata.ReferencePropertyIndex = ...
    PropertyIndices(BaselineIndex);

Metadata.ReferencePropertyName = ...
    ConfigurationNames{BaselineIndex};

Metadata.PairingVerified = true;

Metadata.Alpha = Alpha;

Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;

Stats = struct();

Stats.Metadata = Metadata;

Stats.ConfigurationNames = ConfigurationNames;

Stats.PropertyIndices = PropertyIndices;

Stats.PropertyFields = PropertyFields;

Stats.PropertyNames = PropertyNames;

Stats.BaselineIndex = BaselineIndex;

Stats.BaselineProperty = ...
    PropertyFields{BaselineIndex};

Stats.ContrastIndices = ContrastIndices;

Stats.NumRegions = NumRegions;

Stats.FactorNames = FactorNames;

Stats.SessionNames = SessionNames;

Stats.DirectionNames = DirectionNames;

Stats.SubjectIndices = Info.SubjectIndices;

Stats.KValues = KValues;

Stats.SpectralFractions = SpectralFractions;

Stats.ArchiveInfo = ArchiveInfo;

Stats.AUC = AUC;

Stats.MeanAUC = MeanAUC;

Stats.MeanCurves = MeanCurves;

Stats.MeanPropertyEffects = MeanPropertyEffects;

Stats.CurveSpearman = CurveSpearman;

Stats.CurvePearson = CurvePearson;

Stats.CurveMAD = CurveMAD;

Stats.CurveSignedDifference = ...
    CurveSignedDifference;

Stats.PropertyRankingRho = PropertyRankingRho;

Stats.ComparisonNames = ComparisonNames;

Stats.ContrastMetadata = ContrastMetadata;

Stats.Tests = Tests;

Stats.CrossSessionFindings = CrossSessionFindings;

Stats.Summary = Summary;

Stats.Resampling = Info.CorrectionInfo;

Stats.TestTrainRatio = ...
    Info.NumTest(:)./Info.NumTrain(:);

Stats.CorrectionFactor = Info.Correction;

Stats.Alpha = Alpha;

Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;

Stats.Notes = { ...
    ['AUC integrates over actual spectral ' ...
     'fractions K/R.']; ...
    ['The final spectral interval contains ' ...
     'one harmonic rather than two.']; ...
    ['Normalized fiber density is the ' ...
     'reference structural property.']; ...
    ['Primary inference comprises 16 Cognition ' ...
     'hypotheses in one Holm correction family.']; ...
    ['The realized test/train ratio replaces ' ...
     'the historical nominal ratio of 0.25.']; ...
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

function Contrast = MakeContrast( ...
    Comparison,Session,Direction,X,A,B)
% Construct one hypothesis for the shared
% statistical contrast engine.
%
% Preserve native prediction precision when
% passing curves to the integration routine.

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
    CurveSpearman,CurveMAD,CurveSignedDifference, ...
    CognitionIndex,ProcessingSpeedIndex, ...
    PropertyFields)
% Reproduce the historical Layer 2 behavioral
% summary tables from the consolidated statistics.
%
% The historical summary function integrates
% over K rather than K/R. Both normalized
% integrations are mathematically equivalent.

    NumProperties = numel(PropertyFields);

    NumSessions = 2;

    NumDirections = 2;

    NumCutoffs = numel(KValues);

    NumBehaviorRows = NumProperties* ...
        NumSessions*NumDirections;

    NumAgreementRows = ...
        NumProperties*NumDirections;

    CogRows = cell(NumBehaviorRows,6);

    PSRows = cell(NumBehaviorRows,7);

    ReproRows = cell(NumAgreementRows,5);

    BehaviorRow = 0;

    AgreementRow = 0;



    %% 1. Construct summary rows

    for p = 1:NumProperties

        Property = PropertyFields{p};

        for d = 1:NumDirections

            for s = 1:NumSessions

                BehaviorRow = BehaviorRow+1;

                %% 1.1. Cognition summary

                CogCurve = ...
                    MeanCurves(:,CognitionIndex,s,d,p);

                [MaxR2,IndexMax] = max(CogCurve);

                CogRows(BehaviorRow,:) = { ...
                    Property,s,d, ...
                    MeanAUC(CognitionIndex,s,d,p), ...
                    MaxR2,KValues(IndexMax)};


                %% 1.2. Processing Speed summary

                PSCurve = MeanCurves( ...
                    :,ProcessingSpeedIndex,s,d,p);

                [MaxPS,IndexMax] = max(PSCurve);

                NumPositive = nnz(PSCurve > 0);

                PSRows(BehaviorRow,:) = { ...
                    Property,s,d, ...
                    MaxPS,KValues(IndexMax), ...
                    NumPositive, ...
                    NumPositive/NumCutoffs};
            end


            %% 1.3. Cross-session agreement

            AgreementRow = AgreementRow+1;

            ReproRows(AgreementRow,:) = { ...
                Property,d, ...
                CurveSpearman(CognitionIndex,d,p), ...
                CurveMAD(CognitionIndex,d,p), ...
                CurveSignedDifference( ...
                    CognitionIndex,d,p)};
        end
    end

    assert(BehaviorRow == NumBehaviorRows);

    assert(AgreementRow == NumAgreementRows);



    %% 2. Assemble historical summary tables

    Summary = struct();

    Summary.BehaviorCognition = cell2table( ...
        CogRows,'VariableNames',{ ...
            'Property', ...
            'Session', ...
            'Direction', ...
            'AUC', ...
            'MaxR2', ...
            'KAtMax'});

    Summary.BehaviorProcessingSpeed = cell2table( ...
        PSRows,'VariableNames',{ ...
            'Property', ...
            'Session', ...
            'Direction', ...
            'MaxR2', ...
            'KAtMax', ...
            'NumPositive', ...
            'FracPositive'});

    Summary.CrossSession = cell2table( ...
        ReproRows,'VariableNames',{ ...
            'Property', ...
            'Direction', ...
            'Spearman', ...
            'MAD', ...
            'Bias'});
end