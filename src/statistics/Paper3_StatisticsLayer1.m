function Stats = Paper3_StatisticsLayer1( ...
    Archives,Alpha,MinAbsDeltaAUC)
% Paper3_StatisticsLayer1
%
% Statistical analysis of the influence of atlas
% resolution and subcortical inclusion on behavioral
% prediction performance.
%
% SYNTAX
%
%   Stats = Paper3_StatisticsLayer1(Archives)
%
%   Stats = Paper3_StatisticsLayer1( ...
%       Archives,Alpha,MinAbsDeltaAUC)
%
% DESCRIPTION
%
%   Computes descriptive and inferential statistics
%   for Layer 1 of Paper 3.
%
%   Eight atlas configurations are considered:
%   four Lausanne 2018 parcellation scales, each
%   evaluated with and without subcortical regions.
%
%   Prediction performance is integrated over the
%   common nominal spectral fraction grid.
%
%   Primary inference is restricted to Cognition
%   and comprises seven scientific contrasts:
%
%       Scale 2 minus Scale 1, cortex only
%       Scale 3 minus Scale 2, cortex only
%       Scale 4 minus Scale 3, cortex only
%
%       Full atlas minus cortex only, Scale 1
%       Full atlas minus cortex only, Scale 2
%       Full atlas minus cortex only, Scale 3
%       Full atlas minus cortex only, Scale 4
%
%   Each contrast is evaluated in both acquisition
%   sessions and filtering directions, yielding
%   one Holm correction family of 28 hypotheses.
%
% INPUTS
%
%   Archives
%       4-by-2 cell array of loaded prediction
%       archives.
%
%       Rows correspond to atlas scales 1 to 4.
%
%       Columns correspond to:
%
%           1: Cortex only
%           2: Full atlas
%
%       Each archive must contain:
%
%           Results
%           PredOpts
%           Cfg
%
%       All archives must describe identical
%       participants and prediction partitions.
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
%           x Scale x AtlasCoverage
%
%       MeanAUC
%           Mean normalized AUC across splits.
%
%           Dimensions:
%           Factor x Session x Direction
%           x Scale x AtlasCoverage
%
%       Curves
%           4-by-2 cell array of mean prediction
%           curves and spectral coordinates.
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
%           Factor x Direction x Scale
%           x AtlasCoverage
%
%       ScaleRankingRho
%           Cross-session Spearman correlation
%           between rankings of the four scales.
%
%           Dimensions:
%           Factor x Direction x AtlasCoverage
%
%       SCMeanEffect
%           Mean paired effect of full-atlas
%           inclusion relative to cortex only.
%
%           Dimensions:
%           Factor x Direction x Scale x Session
%
%       SCEffectSameSign
%           Whether the full-atlas effect has the
%           same nonzero sign in both sessions.
%
%           Dimensions:
%           Factor x Direction x Scale
%
%       Summary
%           Historical descriptive summary tables
%           for Cognition, Processing Speed, and
%           cross-session curve agreement.
%
%       Additional fields describe the participants,
%       spectral support, resampling correction,
%       reporting thresholds and archive metadata.
%
% NOTES
%
%   - AUC is computed from raw prediction R2,
%     rather than R2_Cova.
%
%   - All AUC integrations use the 40 common
%     nominal spectral fractions.
%
%   - Actual K values and realized K/R fractions
%     are retained for descriptive peak locations.
%
%   - Peak performance is obtained from the mean
%     prediction curve, not from an average of
%     split-specific maxima.
%
%   - The complete family of 28 primary hypotheses
%     is corrected before effect magnitude is
%     considered.
%
%   - Cross-session findings describe consistency
%     within the same participant cohort, rather
%     than independent-cohort replication.
%
%   - Full-atlas configurations include brainstem
%     regions. Historical subcortex terminology
%     is retained for compatibility.
%
%   - Nonfinite prediction values are rejected.
%     No implicit removal of spectral cutoffs or
%     prediction partitions is performed.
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
%   Script_Layer1,
%   Script_Statistics,
%   Paper3_StatisticsLayer2.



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
    isequal(size(Archives),[4,2]), ...
    'Archives must be a 4-by-2 cell array.');



%% 2. Define analysis conventions

NumScales = 4;

NumVariants = 2;

NumSessions = 2;

NumDirections = 2;

ScaleIndices = 1:NumScales;

VariantNames = { ...
    'NoSubcortex', ...
    'WithSubcortex'};

NominalFractions = (0.025:0.025:1)';

NumCutoffs = numel(NominalFractions);

ExpectedRegions = [ ...
     68,126; ...
    114,172; ...
    216,274; ...
    446,504];

ExpectedCortexOnly = [true,false];

ConfigurationNames = cell(NumScales,NumVariants);

for v = 1:NumVariants

    for sc = 1:NumScales

        ConfigurationNames{sc,v} = sprintf( ...
            'Scale%d_%s',sc,VariantNames{v});
    end
end



%% 3. Validate prediction archives

Reference = Archives{1,1};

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

ArchiveInfo = cell(NumScales,NumVariants);

for v = 1:NumVariants

    for sc = 1:NumScales

        Current = Archives{sc,v};


        %% 3.1. Verify participant and split pairing

        if sc == 1 && v == 1

            CurrentInfo = Info.ArchiveA;

        else

            PairInfo = Paper3_ValidateStatisticalInputs( ...
                Reference,Current);

            assert(PairInfo.PairingVerified, ...
                'Prediction archive pairing was not verified.');

            CurrentInfo = PairInfo.ArchiveB;
        end


        %% 3.2. Verify atlas identity

        assert(CurrentInfo.Scale == sc, ...
            'Incorrect atlas scale at archive (%d,%d).', ...
            sc,v);

        assert(CurrentInfo.IsCortexOnly == ...
            ExpectedCortexOnly(v), ...
            'Incorrect atlas coverage at archive (%d,%d).', ...
            sc,v);

        assert(CurrentInfo.NumRegions == ...
            ExpectedRegions(sc,v), ...
            'Incorrect region count at archive (%d,%d).', ...
            sc,v);

        assert(CurrentInfo.NumConfigurations == 1, ...
            'Expected one prediction configuration.');


        %% 3.3. Verify nominal and realized support

        assert(CurrentInfo.NumCutoffs == NumCutoffs, ...
            'Expected 40 nominal spectral cutoffs.');

        assert(isequal( ...
            double(CurrentInfo.TargetSpectralFractions(:)), ...
            NominalFractions), ...
            'Incorrect nominal spectral fraction grid.');

        R = CurrentInfo.NumRegions;

        ExpectedK = max(round(NominalFractions*R),1);

        assert(isequal( ...
            double(CurrentInfo.KValues(:)),ExpectedK), ...
            'Incorrect rounded spectral cutoffs.');

        assert(max(abs( ...
            CurrentInfo.ActualSpectralFractions(:) ...
            -ExpectedK/R)) <= 1e-12, ...
            'Incorrect realized spectral fractions.');


        %% 3.4. Verify prediction results

        assert(all(isfinite(Current.Results.R2(:))), ...
            'Nonfinite R2 at archive (%d,%d).',sc,v);

        assert(isa(Current.Results.R2,'double'), ...
            'Expected double-precision Layer 1 R2.');

        ArchiveInfo{sc,v} = CurrentInfo;
    end
end



%% 4. Compute AUC and mean prediction curves

AUC = nan( ...
    NumSplits,NumFactors,NumSessions, ...
    NumDirections,NumScales,NumVariants);

Curves = cell(NumScales,NumVariants);

for v = 1:NumVariants

    for sc = 1:NumScales

        Y = Archives{sc,v}.Results.R2;

        CurrentInfo = ArchiveInfo{sc,v};


        %% 4.1. Normalized AUC

        CurrentAUC = GSPTB_ComputeNormalizedAUC( ...
            NominalFractions,Y,1);

        AUC(:,:,:,:,sc,v) = reshape( ...
            CurrentAUC, ...
            NumSplits,NumFactors, ...
            NumSessions,NumDirections);


        %% 4.2. Mean prediction curves

        CurrentCurves = struct();

        CurrentCurves.fraction = NominalFractions;

        CurrentCurves.realizedFraction = ...
            CurrentInfo.ActualSpectralFractions(:);

        CurrentCurves.KValues = ...
            CurrentInfo.KValues(:);

        CurrentCurves.numRegions = ...
            CurrentInfo.NumRegions;

        CurrentCurves.meanR2 = reshape( ...
            mean(Y,2), ...
            NumCutoffs,NumFactors, ...
            NumSessions,NumDirections);

        Curves{sc,v} = CurrentCurves;
    end
end

MeanAUC = reshape(mean(AUC,1), ...
    NumFactors,NumSessions,NumDirections, ...
    NumScales,NumVariants);



%% 5. Descriptive cross-session agreement

CurveDimensions = [ ...
    NumFactors,NumDirections, ...
    NumScales,NumVariants];

CurveSpearman = nan(CurveDimensions);

CurvePearson = nan(CurveDimensions);

CurveMAD = nan(CurveDimensions);

CurveBias = nan(CurveDimensions);

for v = 1:NumVariants

    for sc = 1:NumScales

        Y = Curves{sc,v}.meanR2;

        for b = 1:NumFactors

            for d = 1:NumDirections

                A = Y(:,b,1,d);

                B = Y(:,b,2,d);

                C = Paper3_ComputeCurveConsistency( ...
                    NominalFractions,A,B);

                CurveSpearman(b,d,sc,v) = ...
                    C.SpearmanRho;

                CurvePearson(b,d,sc,v) = ...
                    C.PearsonR;

                CurveMAD(b,d,sc,v) = ...
                    C.MeanAbsoluteDifference;

                CurveBias(b,d,sc,v) = ...
                    C.BiasREST2MinusREST1;
            end
        end
    end
end



%% 6. Cross-session scale-ranking agreement

ScaleRankingRho = nan( ...
    NumFactors,NumDirections,NumVariants);

for b = 1:NumFactors

    for d = 1:NumDirections

        for v = 1:NumVariants

            A = reshape( ...
                MeanAUC(b,1,d,:,v),[],1);

            B = reshape( ...
                MeanAUC(b,2,d,:,v),[],1);

            if all(A == A(1)) || all(B == B(1))

                ScaleRankingRho(b,d,v) = NaN;

            else

                ScaleRankingRho(b,d,v) = ...
                    corr(A,B,'Type','Spearman');
            end
        end
    end
end



%% 7. Primary statistical contrasts

% Contrast orientation:
%
%   A: Reference configuration
%   B: Alternative configuration
%
% The paired effect is always B minus A.

NumScientificContrasts = 7;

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

ContrastType = strings(NumHypotheses,1);

ScaleA = zeros(NumHypotheses,1);

ScaleB = zeros(NumHypotheses,1);

VariantA = zeros(NumHypotheses,1);

VariantB = zeros(NumHypotheses,1);

SessionIndex = zeros(NumHypotheses,1);

DirectionIndex = zeros(NumHypotheses,1);

ComparisonNames = cell(NumScientificContrasts,1);

Row = 0;

for d = 1:NumDirections

    for s = 1:NumSessions


        %% 7.1. Adjacent cortical-scale contrasts

        for sc = 1:NumScales-1

            Row = Row+1;

            Comparison = sprintf( ...
                'Cortex_Scale%d_minus_Scale%d', ...
                sc+1,sc);

            A = Archives{sc,1}.Results.R2( ...
                :,:,CognitionIndex,s,d);

            B = Archives{sc+1,1}.Results.R2( ...
                :,:,CognitionIndex,s,d);

            Contrasts(Row) = MakeContrast( ...
                Comparison,SessionNames{s}, ...
                DirectionNames{d}, ...
                NominalFractions,A,B);

            ContrastIndex(Row) = sc;

            ContrastType(Row) = ...
                "AdjacentCortexScale";

            ScaleA(Row) = sc;

            ScaleB(Row) = sc+1;

            VariantA(Row) = 1;

            VariantB(Row) = 1;

            SessionIndex(Row) = s;

            DirectionIndex(Row) = d;

            ComparisonNames{sc} = Comparison;
        end


        %% 7.2. Full-atlas inclusion contrasts

        for sc = 1:NumScales

            Row = Row+1;

            Comparison = sprintf( ...
                'SubcortexEffect_Scale%d',sc);

            A = Archives{sc,1}.Results.R2( ...
                :,:,CognitionIndex,s,d);

            B = Archives{sc,2}.Results.R2( ...
                :,:,CognitionIndex,s,d);

            Contrasts(Row) = MakeContrast( ...
                Comparison,SessionNames{s}, ...
                DirectionNames{d}, ...
                NominalFractions,A,B);

            ContrastIndex(Row) = 3+sc;

            ContrastType(Row) = "SubcortexEffect";

            ScaleA(Row) = sc;

            ScaleB(Row) = sc;

            VariantA(Row) = 1;

            VariantB(Row) = 2;

            SessionIndex(Row) = s;

            DirectionIndex(Row) = d;

            ComparisonNames{3+sc} = Comparison;
        end
    end
end

assert(Row == NumHypotheses && Row == 28, ...
    'Expected exactly 28 primary hypotheses.');



%% 8. Inferential statistics and reporting

% All primary hypotheses are submitted together
% to the validated statistical engine.

Tests = Paper3_ComputeContrastStatistics( ...
    Contrasts,Info,Alpha);

CrossSessionFindings = ...
    Paper3_ComputeCrossSessionFindings( ...
        Tests,MinAbsDeltaAUC);

assert(Tests.NumContrasts == 28);

% Retain explicit scientific contrast metadata
% separately from the shared statistical results.

ContrastMetadata = table( ...
    ContrastIndex, ...
    string({Contrasts.Name})', ...
    string({Contrasts.Comparison})', ...
    ContrastType, ...
    ScaleA,ScaleB, ...
    VariantA,VariantB, ...
    SessionIndex,DirectionIndex, ...
    'VariableNames',{ ...
        'ContrastIndex', ...
        'Name', ...
        'Comparison', ...
        'ContrastType', ...
        'ScaleA', ...
        'ScaleB', ...
        'VariantA', ...
        'VariantB', ...
        'SessionIndex', ...
        'DirectionIndex'});



%% 9. Descriptive full-atlas effects

SCMeanEffect = nan( ...
    NumFactors,NumDirections, ...
    NumScales,NumSessions);

SCEffectSameSign = false( ...
    NumFactors,NumDirections,NumScales);

for b = 1:NumFactors

    for d = 1:NumDirections

        for sc = 1:NumScales

            for s = 1:NumSessions

                Difference = ...
                    AUC(:,b,s,d,sc,2) ...
                    -AUC(:,b,s,d,sc,1);

                SCMeanEffect(b,d,sc,s) = ...
                    mean(Difference);
            end

            Effect = reshape( ...
                SCMeanEffect(b,d,sc,:),[],1);

            SCEffectSameSign(b,d,sc) = ...
                all(Effect > 0) || all(Effect < 0);
        end
    end
end



%% 10. Historical behavioral summary tables

Summary = MakeBehavioralSummary( ...
    Curves,MeanAUC, ...
    CurveSpearman,CurveMAD,CurveBias, ...
    CognitionIndex,ProcessingSpeedIndex, ...
    VariantNames);



%% 11. Assemble statistical outputs

Metadata = struct();

Metadata.FormatVersion = 1;

Metadata.Layer = 1;

Metadata.LayerName = 'Atlas resolution';

Metadata.PredictionMetric = 'R2';

Metadata.PrimaryFactor = 'Cognition';

Metadata.NumScientificContrasts = ...
    NumScientificContrasts;

Metadata.NumHypotheses = NumHypotheses;

Metadata.NumCrossSessionComparisons = 14;

Metadata.IntegrationConvention = ...
    'Nominal spectral fractions';

Metadata.FullAtlasIncludesBrainstem = true;

Metadata.PairingVerified = true;

Metadata.Alpha = Alpha;

Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;

Stats = struct();

Stats.Metadata = Metadata;

Stats.ConfigurationNames = ConfigurationNames;

Stats.VariantNames = VariantNames;

Stats.ScaleIndices = ScaleIndices;

Stats.NumRegions = ExpectedRegions;

Stats.FactorNames = FactorNames;

Stats.SessionNames = SessionNames;

Stats.DirectionNames = DirectionNames;

Stats.SubjectIndices = Info.SubjectIndices;

Stats.NominalFractions = NominalFractions;

Stats.ArchiveInfo = ArchiveInfo;

Stats.AUC = AUC;

Stats.MeanAUC = MeanAUC;

Stats.Curves = Curves;

Stats.CurveSpearman = CurveSpearman;

Stats.CurvePearson = CurvePearson;

Stats.CurveMAD = CurveMAD;

Stats.CurveBias = CurveBias;

Stats.ScaleRankingRho = ScaleRankingRho;

Stats.ComparisonNames = ComparisonNames;

Stats.ContrastMetadata = ContrastMetadata;

Stats.Tests = Tests;

Stats.CrossSessionFindings = CrossSessionFindings;

Stats.SCMeanEffect = SCMeanEffect;

Stats.SCEffectSameSign = SCEffectSameSign;

Stats.Summary = Summary;

Stats.Resampling = Info.CorrectionInfo;

Stats.TestTrainRatio = ...
    Info.NumTest(:)./Info.NumTrain(:);

Stats.CorrectionFactor = Info.Correction;

Stats.Alpha = Alpha;

Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;

Stats.Notes = { ...
    ['AUC integrates over the common nominal ' ...
     'spectral fraction grid.']; ...
    ['Actual K and K/R are retained for ' ...
     'descriptive peak locations.']; ...
    ['Primary inference comprises 28 Cognition ' ...
     'hypotheses in one Holm correction family.']; ...
    ['Corrected resampled t-tests are approximate ' ...
     'for overlapping family-aware partitions.']; ...
    ['Individual confidence intervals are not ' ...
     'multiplicity-adjusted.']; ...
    ['Main-text reporting requires significance, ' ...
     'matching nonzero signs and sufficient ' ...
     'absolute effect magnitude in both sessions.']; ...
    ['Cross-session agreement is descriptive ' ...
     'and does not establish external replication.']; ...
    ['Full-atlas configurations include ' ...
     'brainstem regions.']};
end



%% Local functions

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

    Contrast.A = double(A);

    Contrast.B = double(B);
end



function Summary = MakeBehavioralSummary( ...
    Curves,MeanAUC, ...
    CurveSpearman,CurveMAD,CurveBias, ...
    CognitionIndex,ProcessingSpeedIndex, ...
    VariantNames)
% Reproduce the historical Layer 1 descriptive
% summary tables from the consolidated statistics.

    NumScales = size(Curves,1);

    NumVariants = size(Curves,2);

    NumSessions = 2;

    NumDirections = 2;

    NumBehaviorRows = NumScales*NumVariants* ...
        NumSessions*NumDirections;

    NumAgreementRows = NumScales*NumVariants* ...
        NumDirections;

    CogRows = cell(NumBehaviorRows,9);

    PSRows = cell(NumBehaviorRows,10);

    ReproRows = cell(NumAgreementRows,8);

    BehaviorRow = 0;

    AgreementRow = 0;



    %% 1. Construct summary rows

    for v = 1:NumVariants

        Condition = VariantNames{v};

        for sc = 1:NumScales

            Current = Curves{sc,v};

            K = Current.KValues;

            ActualFractions = ...
                Current.realizedFraction;

            NominalFractions = Current.fraction;

            Y = Current.meanR2;

            NumCutoffs = numel(K);

            for d = 1:NumDirections

                for s = 1:NumSessions

                    BehaviorRow = BehaviorRow+1;


                    %% 1.1. Cognition summary

                    CogCurve = Y(:,CognitionIndex,s,d);

                    [MaxR2,IndexMax] = max(CogCurve);

                    CogRows(BehaviorRow,:) = { ...
                        sc,Condition,s,d, ...
                        MeanAUC(CognitionIndex,s,d,sc,v), ...
                        MaxR2, ...
                        K(IndexMax), ...
                        ActualFractions(IndexMax), ...
                        NominalFractions(IndexMax)};


                    %% 1.2. Processing Speed summary

                    PSCurve = Y( ...
                        :,ProcessingSpeedIndex,s,d);

                    [MaxPS,IndexMax] = max(PSCurve);

                    NumPositive = nnz(PSCurve > 0);

                    PSRows(BehaviorRow,:) = { ...
                        sc,Condition,s,d, ...
                        MaxPS, ...
                        K(IndexMax), ...
                        ActualFractions(IndexMax), ...
                        NominalFractions(IndexMax), ...
                        NumPositive, ...
                        NumPositive/NumCutoffs};
                end


                %% 1.3. Cross-session agreement

                AgreementRow = AgreementRow+1;

                ReproRows(AgreementRow,:) = { ...
                    sc,Condition,d, ...
                    CurveSpearman(CognitionIndex,d,sc,v), ...
                    CurveMAD(CognitionIndex,d,sc,v), ...
                    CurveBias(CognitionIndex,d,sc,v), ...
                    NumCutoffs,NumCutoffs};
            end
        end
    end

    assert(BehaviorRow == NumBehaviorRows);

    assert(AgreementRow == NumAgreementRows);



    %% 2. Assemble historical summary tables

    Summary = struct();

    Summary.BehaviorCognition = cell2table( ...
        CogRows,'VariableNames',{ ...
            'Scale', ...
            'Subcortex', ...
            'Session', ...
            'Direction', ...
            'AUC', ...
            'MaxR2', ...
            'KAtMax', ...
            'FractionAtMax', ...
            'NominalFractionAtMax'});

    Summary.BehaviorProcessingSpeed = cell2table( ...
        PSRows,'VariableNames',{ ...
            'Scale', ...
            'Subcortex', ...
            'Session', ...
            'Direction', ...
            'MaxR2', ...
            'KAtMax', ...
            'FractionAtMax', ...
            'NominalFractionAtMax', ...
            'NumPositive', ...
            'FracPositive'});

    Summary.CrossSession = cell2table( ...
        ReproRows,'VariableNames',{ ...
            'Scale', ...
            'Subcortex', ...
            'Direction', ...
            'Spearman', ...
            'MAD', ...
            'Bias', ...
            'NumValidSpans', ...
            'NumSpans'});
end