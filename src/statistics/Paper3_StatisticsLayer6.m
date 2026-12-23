function Stats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,FilterArchive,Alpha,MinAbsDeltaAUC)
% PAPER3_STATISTICSLAYER6 Statistical analysis of
% spectral filtering configurations in Paper 3.
%
% SYNTAX
%
%   Stats = Paper3_StatisticsLayer6( ...
%       ReferenceArchive,FilterArchive)
%
%   Stats = Paper3_StatisticsLayer6( ...
%       ReferenceArchive,FilterArchive,Alpha)
%
%   Stats = Paper3_StatisticsLayer6( ...
%       ReferenceArchive,FilterArchive, ...
%       Alpha,MinAbsDeltaAUC)
%
% DESCRIPTION
%
%   Compare four smooth spectral filtering
%   configurations against a rectangular filtering
%   reference, and perform four additional paired
%   comparisons between smooth configurations.
%
%   The rectangular reference uses individualized
%   connectome harmonics derived from normalized
%   fiber density.
%
%   The four smooth configurations combine two
%   filter families (heat and regularized diffusion)
%   with two matching criteria (harmonic indices
%   and spectral power).
%
%   Prediction curves are integrated over the
%   common nominal spectral coordinate K/R.
%
%   Primary statistical inference is restricted
%   to Cognition, with eight scientific contrasts
%   evaluated across two sessions and two spectral
%   directions.
%
%   Holm correction is applied jointly across all
%   32 primary hypotheses.
%
% INPUTS
%
%   ReferenceArchive
%       Scalar structure containing Results,
%       PredOpts and Cfg from the Layer 2 normalized
%       fiber density prediction archive.
%
%   FilterArchive
%       Scalar structure containing Results,
%       PredOpts and Cfg from the Layer 6A
%       prediction archive.
%
%       Results must contain four configurations,
%       identified through FilterLabels,
%       FilterMethods and FilterCriteria.
%
%       EffectiveK and RetainedPower must also
%       be available as descriptive calibration
%       arrays.
%
%   Alpha
%       Significance level.
%
%       Default: 0.05.
%
%   MinAbsDeltaAUC
%       Minimum absolute normalized AUC difference
%       required in both sessions for main-text
%       reporting.
%
%       Default: 0.01.
%
% OUTPUTS
%
%   Stats
%       Scalar structure containing configuration
%       and contrast metadata, normalized AUC,
%       mean prediction curves, descriptive
%       cross-session agreement, paired statistical
%       comparisons, reporting criteria, calibration
%       quantities and behavioral summary tables.
%
%       Main array dimensions:
%
%       AUC:
%           Split x Factor x Session x Direction
%           x Configuration.
%
%       MeanAUC:
%           Factor x Session x Direction
%           x Configuration.
%
%       MeanCurves:
%           Cutoff x Factor x Session x Direction
%           x Configuration.
%
%       ContrastDifferences:
%           Split x Factor x Session x Direction
%           x Contrast.
%
%       EffectiveK and RetainedPower:
%           Cutoff x Session x Direction
%           x SmoothConfiguration.
%
% NOTES
%
%   - Canonical configuration order:
%
%       1. Rectangular_NFD
%       2. Heat_Indices
%       3. Heat_Power
%       4. Regularized_Indices
%       5. Regularized_Power
%
%   - The two archives must contain identical
%     ordered participants, behavioral factors,
%     prediction partitions and prediction settings.
%
%   - Prediction arrays are converted to double
%     precision before integration and averaging,
%     preserving the historical Layer 6 convention.
%
%   - All configurations use the common nominal
%     spectral coordinate K/216.
%
%   - EffectiveK and RetainedPower are descriptive
%     quantities and do not enter the integration
%     or inferential calculations.
%
%   - The calibration arrays contain only the four
%     smooth filtering configurations. No synthetic
%     calibration values are introduced for the
%     rectangular reference.
%
%   - The corrected resampled paired t-test uses
%     realized test/train ratios.
%
%   - Confidence intervals are not adjusted for
%     multiple comparisons.
%
%   - REST1 and REST2 contain the same participants
%     and are not independent replication cohorts.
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
%   Paper3_StatisticsLayer2,
%   Paper3_StatisticsLayer5,
%   Paper3_StatisticsLayer7.



    %% 1. Validate input arguments
    
    narginchk(2,4);
    
    if nargin < 3 || isempty(Alpha)
        Alpha = 0.05;
    end
    
    if nargin < 4 || isempty(MinAbsDeltaAUC)
        MinAbsDeltaAUC = 0.01;
    end
    
    validateattributes(Alpha,{'numeric'}, ...
        {'real','scalar','finite','>',0,'<',1}, ...
        mfilename,'Alpha');
    
    validateattributes(MinAbsDeltaAUC,{'numeric'}, ...
        {'real','scalar','finite','nonnegative'}, ...
        mfilename,'MinAbsDeltaAUC');
    
    Alpha = double(Alpha);
    
    MinAbsDeltaAUC = double(MinAbsDeltaAUC);
    
    
    
    %% 2. Define canonical analysis configurations
    
    
    %% 2.1. Reference and smooth filtering configurations
    
    ReferenceIndex = 1;
    
    ReferencePropertyIndex = 3;
    
    ReferencePropertyName = 'NormalizedFiberDensity';
    
    FilterMethods = { ...
        'heat','heat','regularized','regularized'};
    
    FilterCriteria = { ...
        'indices','power','indices','power'};
    
    FilterLabels = { ...
        'Heat_Indices', ...
        'Heat_Power', ...
        'Regularized_Indices', ...
        'Regularized_Power'};
    
    ConfigurationFields = [ ...
        {'Rectangular_NFD'},FilterLabels];
    
    ConfigurationNames = { ...
        'Rectangular NFD', ...
        'Heat Indices', ...
        'Heat Power', ...
        'Regularized Indices', ...
        'Regularized Power'};
    
    ArchiveIdentifiers = { ...
        'NormalizedFiberDensity','Layer6A'};
    
    NumSmoothConfigurations = numel(FilterLabels);
    
    NumConfigurations = numel(ConfigurationFields);
    
    SmoothConfigurationIndices = 2:5;
    
    
    %% 2.2. Define scientific contrasts
    
    % Columns:
    %
    %   1. Reference configuration A.
    %   2. Comparison configuration B.
    %
    % All differences are computed as B minus A.
    
    ContrastPairs = [ ...
        1,2; ...
        1,3; ...
        1,4; ...
        1,5; ...
        2,3; ...
        4,5; ...
        2,4; ...
        3,5];
    
    ContrastNames = { ...
        'Heat Indices vs Rectangular', ...
        'Heat Power vs Rectangular', ...
        'Regularized Indices vs Rectangular', ...
        'Regularized Power vs Rectangular', ...
        'Heat: Power minus Indices', ...
        'Regularized: Power minus Indices', ...
        'Indices: Regularized minus Heat', ...
        'Power: Regularized minus Heat'};
    
    ContrastTypes = [ ...
        repmat({'Baseline'},1,4), ...
        repmat({'WithinLayer'},1,4)];
    
    NumContrasts = size(ContrastPairs,1);
    
    ComparisonNames = cell(1,NumContrasts);
    
    for c = 1:NumContrasts
    
        a = ContrastPairs(c,1);
    
        b = ContrastPairs(c,2);
    
        ComparisonNames{c} = sprintf('%s_minus_%s', ...
            ConfigurationFields{b}, ...
            ConfigurationFields{a});
    end
    
    ContrastUnits = repmat( ...
        {'Normalized AUC'},1,NumContrasts);
    
    
    
    %% 3. Validate archive structure and pairing
    
    
    %% 3.1. Verify shared prediction settings
    
    Info = Paper3_ValidateStatisticalInputs( ...
        ReferenceArchive,FilterArchive);
    
    assert(Info.PairingVerified, ...
        'Reference and filter archives are not paired.');
    
    ReferenceInfo = Info.ArchiveA;
    
    FilterInfo = Info.ArchiveB;
    
    ReferenceResults = ReferenceArchive.Results;
    
    FilterResults = FilterArchive.Results;
    
    assert(ReferenceInfo.NumConfigurations == 1, ...
        'The reference archive must contain one configuration.');
    
    assert(FilterInfo.NumConfigurations == 4, ...
        'The filter archive must contain four configurations.');
    
    
    %% 3.2. Verify reference configuration identity
    
    assert(all(isfield(ReferenceResults, ...
        {'PropertyIndex','PropertyName'})), ...
        'Reference property metadata are missing.');
    
    assert(isequal( ...
        ReferenceResults.PropertyIndex, ...
        ReferencePropertyIndex), ...
        'The reference must use normalized fiber density.');
    
    assert(ischar(ReferenceResults.PropertyName) ...
        &&strcmp(ReferenceResults.PropertyName, ...
            ReferencePropertyName), ...
        'Unexpected reference property name.');
    
    % Exclude archives originating from alternative
    % harmonic construction or filtering procedures.
    
    ForbiddenReferenceFields = { ...
        'BasisType', ...
        'AffinityKernel', ...
        'GraphShiftOperator', ...
        'FilterLabels', ...
        'FilterMethods', ...
        'FilterCriteria'};
    
    assert(~any(isfield( ...
        ReferenceResults,ForbiddenReferenceFields)), ...
        'Unexpected alternative configuration metadata in reference.');
    
    
    %% 3.3. Verify smooth filter configuration identities
    
    RequiredFilterFields = { ...
        'Layer', ...
        'FilterMethods', ...
        'FilterCriteria', ...
        'FilterLabels', ...
        'EffectiveK', ...
        'RetainedPower'};
    
    assert(all(isfield( ...
        FilterResults,RequiredFilterFields)), ...
        'Required Layer 6A metadata are missing.');
    
    assert(ischar(FilterResults.Layer) ...
        &&strcmp(FilterResults.Layer,'6A'), ...
        'The filter archive must originate from Layer 6A.');
    
    ForbiddenFilterFields = { ...
        'BasisType', ...
        'AffinityKernel', ...
        'GraphShiftOperator'};
    
    assert(~any(isfield( ...
        FilterResults,ForbiddenFilterFields)), ...
        'Unexpected alternative graph metadata in filter archive.');
    
    if isfield(FilterResults,'PropertyIndex')
    
        assert(isequal( ...
            FilterResults.PropertyIndex, ...
            ReferencePropertyIndex), ...
            'Unexpected structural property in filter archive.');
    end
    
    if isfield(FilterResults,'PropertyName')
    
        assert(ischar(FilterResults.PropertyName) ...
            &&strcmp(FilterResults.PropertyName, ...
                ReferencePropertyName), ...
            'Unexpected structural property name in filter archive.');
    end
    
    MetadataFields = { ...
        'FilterMethods','FilterCriteria','FilterLabels'};
    
    for f = 1:numel(MetadataFields)
    
        Current = FilterResults.(MetadataFields{f});
    
        assert(iscell(Current) && isvector(Current) ...
            &&numel(Current) == NumSmoothConfigurations, ...
            'Invalid filter metadata dimensions.');
    
        assert(all(cellfun(@(x) ...
            ischar(x) && isrow(x) && ~isempty(x),Current)), ...
            'Filter metadata must contain character vectors.');
    end
    
    InputMethods = reshape( ...
        FilterResults.FilterMethods,1,[]);
    
    InputCriteria = reshape( ...
        FilterResults.FilterCriteria,1,[]);
    
    InputLabels = reshape( ...
        FilterResults.FilterLabels,1,[]);
    
    % Identify the input position of each canonical
    % smooth filtering configuration.
    
    CanonicalOrder = zeros(1,NumSmoothConfigurations);
    
    for p = 1:NumSmoothConfigurations
    
        Match = find(strcmp(InputLabels,FilterLabels{p}));
    
        assert(isscalar(Match), ...
            'Missing or duplicated filter configuration: %s.', ...
            FilterLabels{p});
    
        assert(strcmp( ...
            InputMethods{Match},FilterMethods{p}), ...
            'Filter method does not match its label.');
    
        assert(strcmp( ...
            InputCriteria{Match},FilterCriteria{p}), ...
            'Filter criterion does not match its label.');
    
        CanonicalOrder(p) = Match;
    end
    
    assert(numel(unique(CanonicalOrder)) ...
        == NumSmoothConfigurations, ...
        'Smooth configuration identities are not unique.');
    
    
    
    %% 4. Verify atlas and spectral support
    
    
    %% 4.1. Expected atlas configuration
    
    NumRegions = 216;
    
    ExpectedRegionIndices = [1:108,136:243]';
    
    KValues = [5:2:215,216]';
    
    SpectralFractions = KValues/NumRegions;
    
    NumCutoffs = numel(KValues);
    
    ArchiveInfo = {ReferenceInfo,FilterInfo};
    
    for p = 1:numel(ArchiveInfo)
    
        Current = ArchiveInfo{p};
    
        assert(Current.Scale == 3, ...
            'Layer 6 requires Lausanne Scale 3.');
    
        assert(Current.IsCortexOnly, ...
            'Layer 6 requires cortex-only predictions.');
    
        assert(Current.NumRegions == NumRegions, ...
            'Unexpected number of cortical regions.');
    
        assert(isequal( ...
            double(Current.RegionIndices(:)), ...
            double(ExpectedRegionIndices)), ...
            'Unexpected cortical region ordering.');
    
        assert(Current.NumCutoffs == NumCutoffs, ...
            'Unexpected number of spectral cutoffs.');
    
        assert(isequal( ...
            double(Current.KValues(:)),KValues), ...
            'Unexpected spectral cutoff grid.');
    
        ActualFractions = double( ...
            Current.ActualSpectralFractions(:));
    
        assert(numel(ActualFractions) == NumCutoffs ...
            &&all(abs(ActualFractions-SpectralFractions) ...
                <= 1e-12), ...
            'Unexpected spectral integration coordinate.');
    end
    
    
    %% 4.2. Prediction dimensions and precision
    
    NumSplits = Info.NumSplits;
    
    FactorNames = Info.FactorNames;
    
    SessionNames = Info.SessionNames;
    
    DirectionNames = Info.DirectionNames;
    
    SubjectIndices = Info.SubjectIndices;
    
    CognitionIndex = Info.CognitionIndex;
    
    NumFactors = numel(FactorNames);
    
    NumSessions = numel(SessionNames);
    
    NumDirections = numel(DirectionNames);
    
    assert(NumFactors == 4);
    
    assert(NumSessions == 2);
    
    assert(NumDirections == 2);
    
    ReferenceDimensions = [ ...
        NumCutoffs,NumSplits,NumFactors, ...
        NumSessions,NumDirections];
    
    FilterDimensions = [ ...
        ReferenceDimensions,NumSmoothConfigurations];
    
    assert(isequal( ...
        size(ReferenceResults.R2),ReferenceDimensions), ...
        'Unexpected reference prediction dimensions.');
    
    assert(isequal( ...
        size(FilterResults.R2),FilterDimensions), ...
        'Unexpected smooth filter prediction dimensions.');
    
    assert(all(isfinite(ReferenceResults.R2(:))), ...
        'Nonfinite reference predictions encountered.');
    
    assert(all(isfinite(FilterResults.R2(:))), ...
        'Nonfinite smooth filter predictions encountered.');
    
    % Preserve historical double-precision arithmetic.
    
    ReferenceR2 = double(ReferenceResults.R2);
    
    FilterR2 = double( ...
        FilterResults.R2(:,:,:,:,:,CanonicalOrder));
    
    
    %% 4.3. Validate descriptive calibration arrays
    
    CalibrationDimensions = [ ...
        NumCutoffs,NumSessions,NumDirections, ...
        NumSmoothConfigurations];
    
    CalibrationFields = {'EffectiveK','RetainedPower'};
    
    for f = 1:numel(CalibrationFields)
    
        Current = FilterResults.(CalibrationFields{f});
    
        assert(isfloat(Current) && isreal(Current), ...
            'Calibration arrays must be real floating-point arrays.');
    
        assert(isequal( ...
            size(Current),CalibrationDimensions), ...
            'Unexpected calibration dimensions.');
    
        assert(all(isfinite(Current(:))), ...
            'Nonfinite calibration quantities encountered.');
    end
    
    EffectiveK = double( ...
        FilterResults.EffectiveK(:,:,:,CanonicalOrder));
    
    RetainedPower = double( ...
        FilterResults.RetainedPower(:,:,:,CanonicalOrder));
    
    % Allow negligible floating-point excursions beyond
    % theoretical bounds, without clipping the values.
    
    CalibrationTolerance = 1e-6;
    
    assert(all(EffectiveK(:) >= -CalibrationTolerance) ...
        &&all(EffectiveK(:) <= ...
            NumRegions+CalibrationTolerance), ...
        'Effective bandwidth lies outside its expected range.');
    
    assert(all(RetainedPower(:) >= -CalibrationTolerance) ...
        &&all(RetainedPower(:) <= 1+CalibrationTolerance), ...
        'Retained power lies outside its expected range.');
    
    
    
    %% 5. Compute normalized AUC and mean prediction curves
    
    
    %% 5.1. Integrate the rectangular reference
    
    ReferenceAUC = reshape( ...
        GSPTB_ComputeNormalizedAUC( ...
            SpectralFractions,ReferenceR2,1), ...
        NumSplits,NumFactors,NumSessions,NumDirections);
    
    ReferenceMeanCurves = reshape( ...
        mean(ReferenceR2,2), ...
        NumCutoffs,NumFactors,NumSessions,NumDirections);
    
    
    %% 5.2. Integrate the smooth filtering configurations
    
    FilterAUC = reshape( ...
        GSPTB_ComputeNormalizedAUC( ...
            SpectralFractions,FilterR2,1), ...
        NumSplits,NumFactors,NumSessions,NumDirections, ...
        NumSmoothConfigurations);
    
    FilterMeanCurves = reshape( ...
        mean(FilterR2,2), ...
        NumCutoffs,NumFactors,NumSessions,NumDirections, ...
        NumSmoothConfigurations);
    
    
    %% 5.3. Assemble canonical configuration arrays
    
    AUC = cat(5,ReferenceAUC,FilterAUC);
    
    MeanCurves = cat(5, ...
        ReferenceMeanCurves,FilterMeanCurves);
    
    MeanAUC = reshape(mean(AUC,1), ...
        NumFactors,NumSessions,NumDirections, ...
        NumConfigurations);
    
    
    
    %% 6. Compute descriptive cross-session agreement
    
    
    %% 6.1. Agreement between mean prediction curves
    
    CurveSpearman = nan( ...
        NumFactors,NumDirections,NumConfigurations);
    
    CurvePearson = nan(size(CurveSpearman));
    
    CurveMAD = nan(size(CurveSpearman));
    
    CurveBias = nan(size(CurveSpearman));
    
    for b = 1:NumFactors
    
        for d = 1:NumDirections
    
            for p = 1:NumConfigurations
    
                Agreement = Paper3_ComputeCurveConsistency( ...
                    SpectralFractions, ...
                    MeanCurves(:,b,1,d,p), ...
                    MeanCurves(:,b,2,d,p));
    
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
    
    
    %% 6.2. Agreement between configuration rankings
    
    RankingRho = nan(NumFactors,NumDirections);
    
    for b = 1:NumFactors
    
        for d = 1:NumDirections
    
            A = reshape(MeanAUC(b,1,d,:),[],1);
    
            B = reshape(MeanAUC(b,2,d,:),[],1);
    
            % Correlation is undefined if either
            % configuration-ranking vector is constant.
    
            if all(A == A(1)) || all(B == B(1))
                continue
            end
    
            RankingRho(b,d) = corr( ...
                A,B,'Type','Spearman');
        end
    end
    
    
    
    %% 7. Compute paired scientific contrasts
    
    
    %% 7.1. Split-wise AUC differences
    
    ContrastDifferences = zeros( ...
        NumSplits,NumFactors,NumSessions,NumDirections, ...
        NumContrasts);
    
    for c = 1:NumContrasts
    
        a = ContrastPairs(c,1);
    
        b = ContrastPairs(c,2);
    
        ContrastDifferences(:,:,:,:,c) = ...
            AUC(:,:,:,:,b)-AUC(:,:,:,:,a);
    end
    
    
    %% 7.2. Descriptive effects across sessions
    
    ContrastEffectREST1 = reshape( ...
        mean(ContrastDifferences(:,:,1,:,:),1), ...
        NumFactors,NumDirections,NumContrasts);
    
    ContrastEffectREST2 = reshape( ...
        mean(ContrastDifferences(:,:,2,:,:),1), ...
        NumFactors,NumDirections,NumContrasts);
    
    ContrastSameSign = ...
        (ContrastEffectREST1 > 0 ...
        &ContrastEffectREST2 > 0) ...
        |(ContrastEffectREST1 < 0 ...
        &ContrastEffectREST2 < 0);
    
    
    
    %% 8. Construct the primary hypothesis family
    
    
    %% 8.1. Initialize contrast definitions
    
    NumHypotheses = ...
        NumContrasts*NumSessions*NumDirections;
    
    Contrasts = repmat(struct( ...
        'Name','', ...
        'Comparison','', ...
        'Session','', ...
        'Direction','', ...
        'X',[], ...
        'A',[], ...
        'B',[]),NumHypotheses,1);
    
    HypothesisContrastIndex = zeros(NumHypotheses,1);
    
    HypothesisSessionIndex = zeros(NumHypotheses,1);
    
    HypothesisDirectionIndex = zeros(NumHypotheses,1);
    
    ReferenceConfigurationIndex = zeros(NumHypotheses,1);
    
    ComparisonConfigurationIndex = zeros(NumHypotheses,1);
    
    HypothesisNames = strings(NumHypotheses,1);
    
    HypothesisComparisons = strings(NumHypotheses,1);
    
    HypothesisContrastNames = strings(NumHypotheses,1);
    
    HypothesisContrastTypes = strings(NumHypotheses,1);
    
    ReferenceQuantity = strings(NumHypotheses,1);
    
    ComparisonQuantity = strings(NumHypotheses,1);
    
    EffectUnits = strings(NumHypotheses,1);
    
    
    %% 8.2. Populate all Cognition hypotheses
    
    % Preserve historical hypothesis ordering:
    %
    %   Direction, session, scientific contrast.
    
    h = 0;
    
    for d = 1:NumDirections
    
        for s = 1:NumSessions
    
            for c = 1:NumContrasts
    
                h = h+1;
    
                a = ContrastPairs(c,1);
    
                b = ContrastPairs(c,2);
    
                Name = sprintf('%s_%s_%s', ...
                    ComparisonNames{c}, ...
                    SessionNames{s},DirectionNames{d});
    
                Contrasts(h).Name = Name;
    
                Contrasts(h).Comparison = ...
                    ComparisonNames{c};
    
                Contrasts(h).Session = SessionNames{s};
    
                Contrasts(h).Direction = DirectionNames{d};
    
                Contrasts(h).X = SpectralFractions;
    
                Contrasts(h).A = reshape( ...
                    AUC(:,CognitionIndex,s,d,a),[],1);
    
                Contrasts(h).B = reshape( ...
                    AUC(:,CognitionIndex,s,d,b),[],1);
    
                HypothesisContrastIndex(h) = c;
    
                HypothesisSessionIndex(h) = s;
    
                HypothesisDirectionIndex(h) = d;
    
                ReferenceConfigurationIndex(h) = a;
    
                ComparisonConfigurationIndex(h) = b;
    
                HypothesisNames(h) = string(Name);
    
                HypothesisComparisons(h) = ...
                    string(ComparisonNames{c});
    
                HypothesisContrastNames(h) = ...
                    string(ContrastNames{c});
    
                HypothesisContrastTypes(h) = ...
                    string(ContrastTypes{c});
    
                ReferenceQuantity(h) = ...
                    string(ConfigurationFields{a});
    
                ComparisonQuantity(h) = ...
                    string(ConfigurationFields{b});
    
                EffectUnits(h) = string(ContrastUnits{c});
            end
        end
    end
    
    assert(h == NumHypotheses);
    
    assert(NumHypotheses == 32);
    
    
    %% 8.3. Construct contrast metadata table
    
    ContrastMetadata = table( ...
        HypothesisContrastIndex, ...
        HypothesisNames, ...
        HypothesisComparisons, ...
        HypothesisContrastNames, ...
        HypothesisContrastTypes, ...
        HypothesisSessionIndex, ...
        HypothesisDirectionIndex, ...
        ReferenceConfigurationIndex, ...
        ComparisonConfigurationIndex, ...
        ReferenceQuantity, ...
        ComparisonQuantity, ...
        EffectUnits, ...
        'VariableNames',{ ...
            'ContrastIndex', ...
            'Name', ...
            'Comparison', ...
            'ContrastName', ...
            'ContrastType', ...
            'SessionIndex', ...
            'DirectionIndex', ...
            'ReferenceConfigurationIndex', ...
            'ComparisonConfigurationIndex', ...
            'ReferenceQuantity', ...
            'ComparisonQuantity', ...
            'EffectUnits'});
    
    
    
    %% 9. Perform primary statistical inference
    
    
    %% 9.1. Corrected resampled tests and Holm correction
    
    Tests = Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,Info,Alpha);
    
    assert(Tests.NumContrasts == NumHypotheses);
    
    assert(strcmp(Tests.CorrectionMethod,'Holm'));
    
    % Verify that the inferential comparisons use
    % exactly the stored split-wise differences.
    
    for h = 1:NumHypotheses
    
        c = HypothesisContrastIndex(h);
    
        s = HypothesisSessionIndex(h);
    
        d = HypothesisDirectionIndex(h);
    
        ExpectedDifference = reshape( ...
            ContrastDifferences(:,CognitionIndex,s,d,c), ...
            [],1);
    
        assert(isequal( ...
            Tests.Results(h).Difference,ExpectedDifference), ...
            'Inferential and descriptive differences disagree.');
    end
    
    
    %% 9.2. Evaluate cross-session reporting criteria
    
    CrossSessionFindings = ...
        Paper3_ComputeCrossSessionFindings( ...
            Tests,MinAbsDeltaAUC);
    
    NumCrossSessionComparisons = ...
        NumContrasts*NumDirections;
    
    assert(numel(CrossSessionFindings) ...
        == NumCrossSessionComparisons);
    
    
    
    %% 10. Construct descriptive behavioral summaries
    
    Summary = BuildBehavioralSummary( ...
        AUC,MeanCurves, ...
        CurveSpearman,CurveMAD,CurveBias, ...
        KValues,FactorNames, ...
        ConfigurationNames,SessionNames,DirectionNames);
    
    
    
    %% 11. Construct configuration and archive metadata
    
    
    %% 11.1. Configuration metadata
    
    ConfigurationIndex = (1:NumConfigurations)';
    
    ConfigurationField = string(ConfigurationFields(:));
    
    ConfigurationName = string(ConfigurationNames(:));
    
    IsReference = [true;false(NumSmoothConfigurations,1)];
    
    ArchiveIndex = [1;2*ones(NumSmoothConfigurations,1)];
    
    ArchiveIdentifier = string( ...
        ArchiveIdentifiers(ArchiveIndex));
    
    ArchiveIdentifier = ArchiveIdentifier(:);
    
    PropertyIndex = repmat( ...
        ReferencePropertyIndex,NumConfigurations,1);
    
    FilterMethod = string( ...
        [{'rectangular'},FilterMethods]');
    
    FilterCriterion = string( ...
        [{'indices'},FilterCriteria]');
    
    CalibrationIndex = [0;(1:NumSmoothConfigurations)'];
    
    ConfigurationMetadata = table( ...
        ConfigurationIndex, ...
        ConfigurationField, ...
        ConfigurationName, ...
        IsReference, ...
        ArchiveIndex, ...
        ArchiveIdentifier, ...
        PropertyIndex, ...
        FilterMethod, ...
        FilterCriterion, ...
        CalibrationIndex);
    
    
    %% 11.2. Source archive metadata
    
    ReferenceInfo.ArchiveIdentifier = ...
        ArchiveIdentifiers{1};
    
    ReferenceInfo.IsReference = true;
    
    ReferenceInfo.PropertyIndex = ReferencePropertyIndex;
    
    ReferenceInfo.PropertyName = ReferencePropertyName;
    
    ReferenceInfo.ConfigurationFields = ...
        ConfigurationFields(ReferenceIndex);
    
    ReferenceInfo.ConfigurationNames = ...
        ConfigurationNames(ReferenceIndex);
    
    ReferenceInfo.FilterMethods = {'rectangular'};
    
    ReferenceInfo.FilterCriteria = {'indices'};
    
    FilterInfo.ArchiveIdentifier = ArchiveIdentifiers{2};
    
    FilterInfo.IsReference = false;
    
    FilterInfo.Layer = '6A';
    
    FilterInfo.PropertyIndex = ReferencePropertyIndex;
    
    FilterInfo.PropertyName = ReferencePropertyName;
    
    FilterInfo.ConfigurationFields = FilterLabels;
    
    FilterInfo.ConfigurationNames = ...
        ConfigurationNames(SmoothConfigurationIndices);
    
    FilterInfo.FilterMethods = FilterMethods;
    
    FilterInfo.FilterCriteria = FilterCriteria;
    
    FilterInfo.FilterLabels = FilterLabels;
    
    ArchiveInfo = {ReferenceInfo,FilterInfo};
    
    
    %% 11.3. Analysis metadata
    
    Metadata = struct();
    
    Metadata.FormatVersion = 1;
    
    Metadata.Layer = 6;
    
    Metadata.LayerName = ...
        'Spectral filter shape and bandwidth matching';
    
    Metadata.PredictionMetric = 'R2';
    
    Metadata.PrimaryFactor = 'Cognition';
    
    Metadata.NumArchives = 2;
    
    Metadata.NumConfigurations = NumConfigurations;
    
    Metadata.NumSmoothConfigurations = ...
        NumSmoothConfigurations;
    
    Metadata.NumScientificContrasts = NumContrasts;
    
    Metadata.NumBaselineContrasts = 4;
    
    Metadata.NumWithinLayerContrasts = 4;
    
    Metadata.NumHypotheses = NumHypotheses;
    
    Metadata.NumCrossSessionComparisons = ...
        NumCrossSessionComparisons;
    
    Metadata.IntegrationConvention = ...
        'Nominal spectral fractions';
    
    Metadata.PredictionIntegrationPrecision = 'double';
    
    Metadata.CalibrationUsedForIntegration = false;
    
    Metadata.CalibrationUsedForInference = false;
    
    Metadata.CalibrationConfigurationIndices = ...
        SmoothConfigurationIndices;
    
    Metadata.AtlasScale = 3;
    
    Metadata.IsCortexOnly = true;
    
    Metadata.ReferencePropertyIndex = ReferencePropertyIndex;
    
    Metadata.ReferencePropertyName = ReferencePropertyName;
    
    Metadata.ReferenceConfiguration = ...
        ConfigurationFields{ReferenceIndex};
    
    Metadata.PairingVerified = Info.PairingVerified;
    
    Metadata.Alpha = Alpha;
    
    Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    
    
    %% 12. Assemble statistical output
    
    Stats = struct();
    
    Stats.Metadata = Metadata;
    
    Stats.ConfigurationFields = ConfigurationFields;
    
    Stats.ConfigurationNames = ConfigurationNames;
    
    Stats.ArchiveIdentifiers = ArchiveIdentifiers;
    
    Stats.ConfigurationMetadata = ConfigurationMetadata;
    
    Stats.ReferenceIndex = ReferenceIndex;
    
    Stats.ReferencePropertyIndex = ReferencePropertyIndex;
    
    Stats.ReferencePropertyName = ReferencePropertyName;
    
    Stats.SmoothConfigurationIndices = ...
        SmoothConfigurationIndices;
    
    Stats.FilterMethods = FilterMethods;
    
    Stats.FilterCriteria = FilterCriteria;
    
    Stats.FilterLabels = FilterLabels;
    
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
    
    Stats.FilterAUC = FilterAUC;
    
    Stats.EffectiveK = EffectiveK;
    
    Stats.RetainedPower = RetainedPower;
    
    Stats.ContrastPairs = ContrastPairs;
    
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
    
    Stats.ContrastTypes = ContrastTypes;
    
    Stats.ContrastUnits = ContrastUnits;
    
    Stats.ContrastMetadata = ContrastMetadata;
    
    Stats.Tests = Tests;
    
    Stats.CrossSessionFindings = CrossSessionFindings;
    
    Stats.Summary = Summary;
    
    Stats.Resampling = Info.CorrectionInfo;
    
    Stats.TestTrainRatio = ...
        mean(Info.NumTest./Info.NumTrain);
    
    Stats.CorrectionFactor = Info.Correction;
    
    Stats.Alpha = Alpha;
    
    Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    Stats.Notes = { ...
        'Primary inference is restricted to Cognition.'; ...
        'Four contrasts compare smooth filters against the rectangular NFD reference.'; ...
        'Four contrasts compare smooth filtering configurations.'; ...
        'All contrasts are computed as B minus A.'; ...
        'Normalized AUC uses the common nominal K/216 coordinate.'; ...
        'Effective bandwidth and retained power are descriptive only.'; ...
        'Calibration arrays contain the four smooth configurations only.'; ...
        'Holm correction covers all 32 Cognition hypotheses.'; ...
        'Corrected resampled tests approximate dependence between overlapping splits.'; ...
        'The correction uses realized test/train ratios.'; ...
        'REST1 and REST2 contain the same participants.'; ...
        'Confidence intervals are not multiplicity-adjusted.'; ...
        'Main-text reporting requires significance, consistent nonzero signs and sufficient absolute effects in both sessions.'; ...
        'All-factor curve agreement and ranking statistics are descriptive extensions.'};
end



%% Local functions

function Summary = BuildBehavioralSummary( ...
    AUC,MeanCurves,CurveSpearman,CurveMAD,CurveBias, ...
    KValues,FactorNames,ConfigurationNames, ...
    SessionNames,DirectionNames)
    % BUILDBEHAVIORALSUMMARY Construct harmonized
    % descriptive behavioral summary tables.
    %
    % These summaries extend the historical Layer 6A
    % outputs without introducing additional hypotheses.
    
    Cog = find(strcmp(FactorNames,'Cognition'));
    
    PS = find(strcmp(FactorNames,'ProcessingSpeed'));
    
    assert(isscalar(Cog) && isscalar(PS), ...
        'Required behavioral factors are missing.');
    
    NumConfigurations = numel(ConfigurationNames);
    
    NumSessions = numel(SessionNames);
    
    NumDirections = numel(DirectionNames);
    
    NumCutoffs = numel(KValues);
    
    NumRows = ...
        NumConfigurations*NumSessions*NumDirections;
    
    NumCrossRows = NumConfigurations*NumDirections;
    
    
    
    %% 1. Initialize behavioral summary columns
    
    Filter = strings(NumRows,1);
    
    Session = zeros(NumRows,1);
    
    Direction = zeros(NumRows,1);
    
    CognitionAUC = zeros(NumRows,1);
    
    CognitionMaxR2 = zeros(NumRows,1);
    
    CognitionKAtMax = zeros(NumRows,1);
    
    ProcessingSpeedMaxR2 = zeros(NumRows,1);
    
    ProcessingSpeedKAtMax = zeros(NumRows,1);
    
    NumPositive = zeros(NumRows,1);
    
    FracPositive = zeros(NumRows,1);
    
    
    
    %% 2. Initialize cross-session summary columns
    
    CrossFilter = strings(NumCrossRows,1);
    
    CrossDirection = zeros(NumCrossRows,1);
    
    Spearman = nan(NumCrossRows,1);
    
    MAD = nan(NumCrossRows,1);
    
    Bias = nan(NumCrossRows,1);
    
    
    
    %% 3. Populate descriptive summary quantities
    
    i = 0;
    
    j = 0;
    
    for p = 1:NumConfigurations
    
        for s = 1:NumSessions
    
            for d = 1:NumDirections
    
                i = i+1;
    
                Filter(i) = string(ConfigurationNames{p});
    
                Session(i) = s;
    
                Direction(i) = d;
    
                % Cognition.
    
                CognitionCurve = MeanCurves(:,Cog,s,d,p);
    
                CognitionAUC(i) = mean(AUC(:,Cog,s,d,p));
    
                [CognitionMaxR2(i),Index] = ...
                    max(CognitionCurve);
    
                CognitionKAtMax(i) = KValues(Index);
    
                % Processing Speed.
    
                ProcessingSpeedCurve = ...
                    MeanCurves(:,PS,s,d,p);
    
                [ProcessingSpeedMaxR2(i),Index] = ...
                    max(ProcessingSpeedCurve);
    
                ProcessingSpeedKAtMax(i) = KValues(Index);
    
                NumPositive(i) = ...
                    nnz(ProcessingSpeedCurve > 0);
    
                FracPositive(i) = ...
                    NumPositive(i)/NumCutoffs;
            end
        end
    
        % Cognition cross-session agreement.
    
        for d = 1:NumDirections
    
            j = j+1;
    
            CrossFilter(j) = string(ConfigurationNames{p});
    
            CrossDirection(j) = d;
    
            Spearman(j) = CurveSpearman(Cog,d,p);
    
            MAD(j) = CurveMAD(Cog,d,p);
    
            Bias(j) = CurveBias(Cog,d,p);
        end
    end
    
    assert(i == NumRows);
    
    assert(j == NumCrossRows);
    
    
    
    %% 4. Assemble summary tables
    
    Summary = struct();
    
    Summary.BehaviorCognition = table( ...
        Filter,Session,Direction, ...
        CognitionAUC,CognitionMaxR2,CognitionKAtMax, ...
        'VariableNames',{ ...
            'Filter','Session','Direction', ...
            'AUC','MaxR2','KAtMax'});
    
    Summary.BehaviorProcessingSpeed = table( ...
        Filter,Session,Direction, ...
        ProcessingSpeedMaxR2,ProcessingSpeedKAtMax, ...
        NumPositive,FracPositive, ...
        'VariableNames',{ ...
            'Filter','Session','Direction', ...
            'MaxR2','KAtMax','NumPositive','FracPositive'});
    
    Summary.CrossSession = table( ...
        CrossFilter,CrossDirection,Spearman,MAD,Bias, ...
        'VariableNames',{ ...
            'Filter','Direction','Spearman','MAD','Bias'});
end