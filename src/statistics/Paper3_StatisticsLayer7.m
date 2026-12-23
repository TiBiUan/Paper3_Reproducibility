function Stats = Paper3_StatisticsLayer7( ...
    Archive,Alpha,MinAbsDeltaAUC)
% PAPER3_STATISTICSLAYER7 Statistical analysis of output features.
%
% Syntax:
%   Stats = Paper3_StatisticsLayer7(Archive)
%   Stats = Paper3_StatisticsLayer7(Archive,Alpha)
%   Stats = Paper3_StatisticsLayer7( ...
%       Archive,Alpha,MinAbsDeltaAUC)
%
% Description:
%   Computes the behavioral prediction statistics for Layer 7
%   of Paper 3, which investigates the influence of the output
%   feature representation on predictive utility.
%
%   Thirteen feature configurations are considered, including
%   seven direction-specific representations and six joint
%   low-/high-frequency representations.
%
%   Direction-specific features are compared against filtered
%   functional connectivity (FC) over the complete spectral
%   support (K = 5:2:215, followed by K = 216).
%
%   Joint features are compared against both low- and high-pass
%   FC over the common restricted support (K = 5:2:215).
%
%   Primary inference concerns Cognition and comprises 48
%   paired comparisons, with Holm correction across the
%   complete Layer 7 hypothesis family.
%
% Inputs:
%   Archive:
%       Scalar structure containing Results, PredOpts and Cfg,
%       as saved by Script_Layer7.m.
%
%   Alpha:
%       Significance level. Default: 0.05.
%
%   MinAbsDeltaAUC:
%       Minimum absolute mean normalized AUC difference
%       required in both sessions for main-text retention.
%       Default: 0.01.
%
% Outputs:
%   Stats:
%       Structure containing configuration metadata, spectral
%       support, split-level AUCs, mean prediction curves,
%       paired contrasts, inferential statistics, cross-session
%       findings and descriptive behavioral summaries.
%
% Notes:
%   - Joint features are stored exclusively at direction
%     index 1. Their second direction and terminal cutoff
%     remain structurally undefined.
%
%   - The direction of a joint-feature contrast identifies
%     the FC reference direction, not an intrinsic filtering
%     direction of the joint feature.
%
%   - Primary AUC integration and mean prediction curves
%     preserve the native prediction precision.
%
%   - Integrated AUCs are converted to double precision
%     before inferential subtraction.
%
%   - Historical supplementary behavioral summaries use
%     double-precision prediction arrays.
%
%   - Pearson-versus-cosine comparisons remain descriptive
%     and are not included in the primary hypothesis family.
%
%   - Cross-session agreement does not constitute independent
%     participant-level replication.
%
% Dependencies:
%   Paper3_ValidateStatisticalInputs
%   GSPTB_ComputeNormalizedAUC
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%
% See also:
%   Script_Layer7, Paper3_StatisticsLayer6,
%   Paper3_ComputeAUCContrastStatistics.



    %% 1. Default arguments and input validation
    
    if nargin < 2 || isempty(Alpha)
    
        Alpha = 0.05;
    end
    
    if nargin < 3 || isempty(MinAbsDeltaAUC)
    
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
    
    Info = Paper3_ValidateStatisticalInputs(Archive);
    
    F = Archive.Results;
    
    
    
    %% 2. Canonical feature configuration metadata
    
    
    %% 2.1. Feature labels
    
    FeatureLabels = { ...
        'FC', ...
        'Cov_off', ...
        'Cov_full', ...
        'Variance_Pearson', ...
        'Variance_Cosine', ...
        'Energy_Pearson', ...
        'Energy_Cosine', ...
        'LogSDI_Pearson', ...
        'LogSDI_Cosine', ...
        'CrossRegional_Pearson', ...
        'CrossRegional_Cosine', ...
        'CrossOff', ...
        'CrossFull'};
    
    NumFeatures = numel(FeatureLabels);
    
    ReferenceIndex = 1;
    
    DirectionSpecificIndices = 1:7;
    
    JointFeatureIndices = 8:13;
    
    ContrastIndices = 2:13;
    
    FeatureIsJoint = [false(1,7),true(1,6)];
    
    FeatureIsCosine = false(1,NumFeatures);
    
    FeatureIsCosine([5,7,9,11]) = true;
    
    JointDirectionIndex = 1;
    
    KernelPairs = [4,5;6,7;8,9;10,11];
    
    
    %% 2.2. Required archive metadata
    
    RequiredFields = { ...
        'Layer', ...
        'FeatureLabels', ...
        'FeatureDimension', ...
        'FeatureIsJoint', ...
        'FeatureIsCosine', ...
        'DirectionLabels', ...
        'JointDirectionIndex'};
    
    assert(all(isfield(F,RequiredFields)), ...
        'Missing Layer 7 configuration metadata.');
    
    assert(strcmp(F.Layer,'7'), ...
        'The supplied archive is not a Layer 7 archive.');
    
    assert(Info.ArchiveA.NumConfigurations == NumFeatures, ...
        'Unexpected number of Layer 7 configurations.');
    
    assert(iscellstr(F.FeatureLabels) || ...
        isstring(F.FeatureLabels), ...
        'Invalid feature labels.');
    
    assert(isvector(F.FeatureLabels) && ...
        numel(F.FeatureLabels) == NumFeatures, ...
        'Unexpected feature label dimensions.');
    
    InputLabels = cellstr(string(F.FeatureLabels(:)));
    
    assert(numel(unique(InputLabels)) == NumFeatures, ...
        'Duplicate feature labels.');
    
    [Found,CanonicalOrder] = ...
        ismember(FeatureLabels,InputLabels);
    
    assert(all(Found), ...
        'Missing or unrecognized Layer 7 feature labels.');
    
    
    %% 2.3. Atlas and feature dimensions
    
    NumRegions = Info.ArchiveA.NumRegions;
    
    assert(Info.ArchiveA.Scale == 3 && ...
        Info.ArchiveA.IsCortexOnly && NumRegions == 216, ...
        'Layer 7 requires the Scale 3 cortical atlas.');
    
    ExpectedRegionIndices = [1:108,136:243]';
    
    assert(isequal( ...
        double(Info.ArchiveA.RegionIndices(:)), ...
        ExpectedRegionIndices), ...
        'Unexpected cortical region ordering.');
    
    NumEdges = NumRegions*(NumRegions-1)/2;
    
    FeatureDimension = [ ...
        NumEdges, ...
        NumEdges, ...
        NumEdges+NumRegions, ...
        repmat(NumRegions,1,8), ...
        NumRegions*(NumRegions-1), ...
        NumRegions^2];
    
    validateattributes(F.FeatureDimension,{'numeric'}, ...
        {'real','finite','vector','integer','positive', ...
        'numel',NumFeatures});
    
    InputDimension = double(F.FeatureDimension(:));
    
    assert(isequal( ...
        reshape(InputDimension(CanonicalOrder),1,[]), ...
        FeatureDimension), ...
        'Unexpected feature dimensions.');
    
    
    %% 2.4. Joint and cosine indicators
    
    assert(islogical(F.FeatureIsJoint) && ...
        isvector(F.FeatureIsJoint) && ...
        numel(F.FeatureIsJoint) == NumFeatures, ...
        'Invalid joint-feature indicators.');
    
    assert(islogical(F.FeatureIsCosine) && ...
        isvector(F.FeatureIsCosine) && ...
        numel(F.FeatureIsCosine) == NumFeatures, ...
        'Invalid cosine-kernel indicators.');
    
    InputIsJoint = F.FeatureIsJoint(:);
    
    InputIsCosine = F.FeatureIsCosine(:);
    
    assert(isequal( ...
        reshape(InputIsJoint(CanonicalOrder),1,[]), ...
        FeatureIsJoint), ...
        'Incorrect joint-feature indicators.');
    
    assert(isequal( ...
        reshape(InputIsCosine(CanonicalOrder),1,[]), ...
        FeatureIsCosine), ...
        'Incorrect cosine-kernel indicators.');
    
    assert(isnumeric(F.JointDirectionIndex) && ...
        isscalar(F.JointDirectionIndex) && ...
        F.JointDirectionIndex == JointDirectionIndex, ...
        'Unexpected joint direction index.');
    
    
    %% 2.5. Configuration metadata table
    
    ConfigurationMetadata = table( ...
        (1:NumFeatures)', ...
        string(FeatureLabels(:)), ...
        FeatureDimension(:), ...
        FeatureIsJoint(:), ...
        FeatureIsCosine(:), ...
        (1:NumFeatures)' == ReferenceIndex, ...
        'VariableNames',{ ...
        'FeatureIndex', ...
        'FeatureLabel', ...
        'FeatureDimension', ...
        'IsJoint', ...
        'IsCosine', ...
        'IsReference'});
    
    
    
    %% 3. Spectral support and structural missingness
    
    
    %% 3.1. Spectral coordinates
    
    KValues = double(Info.ArchiveA.KValues(:));
    
    ExpectedKValues = [5:2:215,216]';
    
    assert(isequal(KValues,ExpectedKValues), ...
        'Unexpected Layer 7 spectral cutoffs.');
    
    NumK = numel(KValues);
    
    SpectralFractions = KValues/NumRegions;
    
    assert(all(abs( ...
        double(Info.ArchiveA.ActualSpectralFractions(:))- ...
        SpectralFractions) <= 1e-12), ...
        'Inconsistent spectral fractions.');
    
    FullIndices = (1:NumK)';
    
    RestrictedIndices = find(KValues < NumRegions);
    
    FullSpectralFractions = ...
        SpectralFractions(FullIndices);
    
    RestrictedSpectralFractions = ...
        SpectralFractions(RestrictedIndices);
    
    FullIntegrationBounds = ...
        FullSpectralFractions([1,end])';
    
    RestrictedIntegrationBounds = ...
        RestrictedSpectralFractions([1,end])';
    
    NumFullCutoffs = numel(FullIndices);
    
    NumRestrictedCutoffs = numel(RestrictedIndices);
    
    
    %% 3.2. Valid feature support
    
    NumDirections = 2;
    
    ValidSupport = false( ...
        NumK,NumDirections,NumFeatures);
    
    ValidSupport(:,:,DirectionSpecificIndices) = true;
    
    ValidSupport(RestrictedIndices,JointDirectionIndex, ...
        JointFeatureIndices) = true;
    
    FeatureNumCutoffs = ...
        reshape(sum(ValidSupport,1), ...
        NumDirections,NumFeatures);
    
    FeatureDirectionValid = FeatureNumCutoffs > 0;
    
    
    %% 3.3. Canonical prediction ordering
    
    R2 = F.R2(:,:,:,:,:,CanonicalOrder);
    
    R2_Cova = F.R2_Cova(:,:,:,:,:,CanonicalOrder);
    
    LambdaOpt = F.LambdaOpt(:,:,:,:,:,CanonicalOrder);
    
    PredictionPrecision = class(R2);
    
    NumSplits = Info.NumSplits;
    
    NumFactors = numel(Info.FactorNames);
    
    NumSessions = numel(Info.SessionNames);
    
    CognitionIndex = Info.CognitionIndex;
    
    NormalizedFactorNames = regexprep( ...
        string(Info.FactorNames),'[ _-]','');
    
    ProcessingSpeedIndex = find(strcmpi( ...
        NormalizedFactorNames,'ProcessingSpeed'));
    
    assert(isscalar(ProcessingSpeedIndex), ...
        'Unable to identify Processing Speed uniquely.');
    
    
    %% 3.4. Structural missingness validation
    
    NumStructurallyUndefinedR2 = 0;
    
    NumDefinedR2 = 0;
    
    for f = 1:NumFeatures
    
        for d = 1:NumDirections
    
            ValidIndices = find(ValidSupport(:,d,f));
    
            InvalidIndices = find(~ValidSupport(:,d,f));
    
            Defined = R2(ValidIndices,:,:,:,d,f);
    
            assert(all(isfinite(Defined(:))), ...
                ['Nonfinite R2 on defined support: ', ...
                'feature %s, direction %d.'], ...
                FeatureLabels{f},d);
    
            NumDefinedR2 = NumDefinedR2+numel(Defined);
    
            if ~isempty(InvalidIndices)
    
                UndefinedR2 = ...
                    R2(InvalidIndices,:,:,:,d,f);
    
                UndefinedCova = ...
                    R2_Cova(InvalidIndices,:,:,:,d,f);
    
                UndefinedLambda = ...
                    LambdaOpt(InvalidIndices,:,:,:,d,f);
    
                assert(all(isnan(UndefinedR2(:))), ...
                    ['Unexpected R2 outside valid support: ', ...
                    'feature %s, direction %d.'], ...
                    FeatureLabels{f},d);
    
                assert(all(isnan(UndefinedCova(:))), ...
                    ['Unexpected R2_Cova outside valid ', ...
                    'support: feature %s, direction %d.'], ...
                    FeatureLabels{f},d);
    
                assert(all(isnan(UndefinedLambda(:))), ...
                    ['Unexpected LambdaOpt outside valid ', ...
                    'support: feature %s, direction %d.'], ...
                    FeatureLabels{f},d);
    
                NumStructurallyUndefinedR2 = ...
                    NumStructurallyUndefinedR2+ ...
                    numel(UndefinedR2);
            end
        end
    end
    
    assert(NumDefinedR2+NumStructurallyUndefinedR2 == ...
        numel(R2), ...
        'Inconsistent structural support accounting.');
    
    StructuralMissingness = struct();
    
    StructuralMissingness.Verified = true;
    
    StructuralMissingness.NumDefinedR2 = NumDefinedR2;
    
    StructuralMissingness.NumUndefinedR2 = ...
        NumStructurallyUndefinedR2;
    
    StructuralMissingness.NumUndefinedR2_Cova = ...
        NumStructurallyUndefinedR2;
    
    StructuralMissingness.NumUndefinedLambdaOpt = ...
        NumStructurallyUndefinedR2;
    
    
    
    %% 4. Split-level normalized AUC and mean curves
    
    
    %% 4.1. Output initialization
    
    AUC = nan( ...
        NumSplits,NumFactors,NumSessions, ...
        NumDirections,NumFeatures);
    
    MeanAUC = nan( ...
        NumFactors,NumSessions, ...
        NumDirections,NumFeatures);
    
    MeanCurves = reshape(mean(R2,2), ...
        NumK,NumFactors,NumSessions, ...
        NumDirections,NumFeatures);
    
    ReferenceAUCRestricted = nan( ...
        NumSplits,NumFactors,NumSessions,NumDirections);
    
    MeanReferenceAUCRestricted = nan( ...
        NumFactors,NumSessions,NumDirections);
    
    
    %% 4.2. Feature-specific integration
    
    % Preserve native precision during integration and averaging.
    % Convert integrated AUCs to double for subsequent inference.
    
    for f = 1:NumFeatures
    
        for d = 1:NumDirections
    
            if ~FeatureDirectionValid(d,f)
    
                continue;
            end
    
            Indices = find(ValidSupport(:,d,f));
    
            X = SpectralFractions(Indices);
    
            for s = 1:NumSessions
    
                for b = 1:NumFactors
    
                    Y = reshape( ...
                        R2(Indices,:,b,s,d,f), ...
                        numel(Indices),NumSplits);
    
                    CurrentAUC = ...
                        GSPTB_ComputeNormalizedAUC(X,Y,1);
    
                    AUC(:,b,s,d,f) = ...
                        double(CurrentAUC(:));
    
                    MeanAUC(b,s,d,f) = ...
                        double(mean(CurrentAUC));
                end
            end
        end
    end
    
    
    %% 4.3. Full-support FC reference
    
    ReferenceAUCFull = AUC(:,:,:,:,ReferenceIndex);
    
    MeanReferenceAUCFull = ...
        MeanAUC(:,:,:,ReferenceIndex);
    
    
    %% 4.4. Restricted-support FC reference
    
    for d = 1:NumDirections
    
        for s = 1:NumSessions
    
            for b = 1:NumFactors
    
                Y = reshape( ...
                    R2(RestrictedIndices,:,b,s,d, ...
                    ReferenceIndex), ...
                    NumRestrictedCutoffs,NumSplits);
    
                CurrentAUC = ...
                    GSPTB_ComputeNormalizedAUC( ...
                    RestrictedSpectralFractions,Y,1);
    
                ReferenceAUCRestricted(:,b,s,d) = ...
                    double(CurrentAUC(:));
    
                MeanReferenceAUCRestricted(b,s,d) = ...
                    double(mean(CurrentAUC));
            end
        end
    end
    
    
    
    %% 5. Feature-specific cross-session consistency
    
    CurveSpearman = nan( ...
        NumFactors,NumDirections,NumFeatures);
    
    CurvePearson = nan( ...
        NumFactors,NumDirections,NumFeatures);
    
    CurveMAD = nan( ...
        NumFactors,NumDirections,NumFeatures);
    
    CurveBias = nan( ...
        NumFactors,NumDirections,NumFeatures);
    
    for f = 1:NumFeatures
    
        for d = 1:NumDirections
    
            if ~FeatureDirectionValid(d,f)
    
                continue;
            end
    
            Indices = find(ValidSupport(:,d,f));
    
            X = SpectralFractions(Indices);
    
            for b = 1:NumFactors
    
                Y1 = MeanCurves(Indices,b,1,d,f);
    
                Y2 = MeanCurves(Indices,b,2,d,f);
    
                Agreement = Paper3_ComputeCurveConsistency( ...
                    X,Y1,Y2);
    
                CurveSpearman(b,d,f) = ...
                    Agreement.SpearmanRho;
    
                CurvePearson(b,d,f) = ...
                    Agreement.PearsonR;
    
                CurveMAD(b,d,f) = ...
                    Agreement.MeanAbsoluteDifference;
    
                CurveBias(b,d,f) = ...
                    Agreement.BiasREST2MinusREST1;
            end
        end
    end
    
    
    
    %% 6. Paired alternative-reference contrasts
    
    
    %% 6.1. Contrast initialization
    
    NumScientificContrasts = numel(ContrastIndices);
    
    NumHypotheses = NumScientificContrasts* ...
        NumDirections*NumSessions;
    
    ComparisonNames = cell(1,NumScientificContrasts);
    
    ContrastDifferences = nan( ...
        NumSplits,NumFactors,NumSessions, ...
        NumDirections,NumScientificContrasts);
    
    Contrasts = repmat(struct( ...
        'Name','', ...
        'Comparison','', ...
        'Session','', ...
        'Direction','', ...
        'X',[], ...
        'A',[], ...
        'B',[]),NumHypotheses,1);
    
    MetadataRows = cell(NumHypotheses,11);
    
    h = 0;
    
    
    %% 6.2. Direction-specific and joint contrasts
    
    % Preserve historical feature-direction-session ordering.
    %
    % For joint features, d identifies the FC reference
    % direction, whereas FeatureDirection is always 1.
    
    for c = 1:NumScientificContrasts
    
        f = ContrastIndices(c);
    
        ComparisonNames{c} = ...
            sprintf('%s_minus_FC',FeatureLabels{f});
    
        if FeatureIsJoint(f)
    
            X = RestrictedSpectralFractions;
    
            ReferenceAUC = ReferenceAUCRestricted;
    
        else
    
            X = FullSpectralFractions;
    
            ReferenceAUC = ReferenceAUCFull;
        end
    
        for d = 1:NumDirections
    
            if FeatureIsJoint(f)
    
                FeatureDirection = JointDirectionIndex;
    
            else
    
                FeatureDirection = d;
            end
    
            for s = 1:NumSessions
    
                ReferenceValues = ReferenceAUC(:,:,s,d);
    
                FeatureValues = ...
                    AUC(:,:,s,FeatureDirection,f);
    
                ContrastDifferences(:,:,s,d,c) = ...
                    FeatureValues-ReferenceValues;
    
                h = h+1;
    
                Name = sprintf('%s_%s_%s', ...
                    ComparisonNames{c}, ...
                    Info.SessionNames{s}, ...
                    Info.DirectionNames{d});
    
                Contrasts(h).Name = Name;
    
                Contrasts(h).Comparison = ...
                    ComparisonNames{c};
    
                Contrasts(h).Session = ...
                    Info.SessionNames{s};
    
                Contrasts(h).Direction = ...
                    Info.DirectionNames{d};
    
                Contrasts(h).X = X;
    
                Contrasts(h).A = ...
                    ReferenceValues(:,CognitionIndex);
    
                Contrasts(h).B = ...
                    FeatureValues(:,CognitionIndex);
    
                MetadataRows(h,:) = { ...
                    h, ...
                    string(Name), ...
                    string(ComparisonNames{c}), ...
                    f, ...
                    string(FeatureLabels{f}), ...
                    FeatureIsJoint(f), ...
                    FeatureDirection, ...
                    d, ...
                    s, ...
                    numel(X), ...
                    X([1,end])'};
            end
        end
    end
    
    assert(h == NumHypotheses && NumHypotheses == 48, ...
        'Unexpected Layer 7 hypothesis count.');
    
    ContrastMetadata = cell2table(MetadataRows, ...
        'VariableNames',{ ...
        'ContrastIndex', ...
        'Name', ...
        'Comparison', ...
        'FeatureIndex', ...
        'FeatureLabel', ...
        'FeatureIsJoint', ...
        'FeatureDirectionIndex', ...
        'FCReferenceDirectionIndex', ...
        'SessionIndex', ...
        'NumCutoffs', ...
        'IntegrationBounds'});
    
    
    %% 6.3. Mean contrast effects
    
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
    
    
    
    %% 7. Primary inference and cross-session reporting
    
    Tests = Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,Info,Alpha);
    
    CrossSessionFindings = ...
        Paper3_ComputeCrossSessionFindings( ...
        Tests,MinAbsDeltaAUC);
    
    
    
    %% 8. Descriptive Pearson-versus-cosine differences
    
    
    %% 8.1. Split-level AUC differences
    
    NumKernelPairs = size(KernelPairs,1);
    
    KernelAUCDifferences = nan( ...
        NumSplits,NumFactors,NumSessions, ...
        NumDirections,NumKernelPairs);
    
    KernelRows = cell(12,5);
    
    Row = 0;
    
    for p = 1:NumKernelPairs
    
        PearsonIndex = KernelPairs(p,1);
    
        CosineIndex = KernelPairs(p,2);
    
        for s = 1:NumSessions
    
            for d = 1:NumDirections
    
                if ~FeatureDirectionValid(d,PearsonIndex)
    
                    continue;
                end
    
                Difference = ...
                    AUC(:,:,s,d,CosineIndex)- ...
                    AUC(:,:,s,d,PearsonIndex);
    
                KernelAUCDifferences(:,:,s,d,p) = ...
                    Difference;
    
                CognitionDifference = ...
                    Difference(:,CognitionIndex);
    
                % Reproduce the native-precision subtraction
                % used in the historical descriptive script.
    
                if strcmp(PredictionPrecision,'single')
    
                    CognitionDifference = ...
                        single(AUC(:,CognitionIndex,s,d, ...
                        CosineIndex))- ...
                        single(AUC(:,CognitionIndex,s,d, ...
                        PearsonIndex));
                end
    
                Row = Row+1;
    
                KernelRows(Row,:) = { ...
                    string(FeatureLabels{CosineIndex}), ...
                    s, ...
                    d, ...
                    double(mean(CognitionDifference)), ...
                    double(std(CognitionDifference,0))};
            end
        end
    end
    
    assert(Row == 12, ...
        'Unexpected number of kernel comparisons.');
    
    KernelDifferences = cell2table(KernelRows, ...
        'VariableNames',{ ...
        'CosineFeature', ...
        'Session', ...
        'Direction', ...
        'MeanCosineMinusPearson', ...
        'SplitSD'});
    
    
    %% 8.2. Mean kernel differences
    
    MeanKernelAUCDifferences = reshape( ...
        mean(KernelAUCDifferences,1), ...
        NumFactors,NumSessions, ...
        NumDirections,NumKernelPairs);
    
    
    
    %% 9. Historical descriptive summaries
    
    
    %% 9.1. Primary statistical-script summaries
    
    % Historical Cognition AUC organization:
    % [Feature, Session, Direction].
    
    AUCMeans = permute( ...
        reshape(MeanAUC(CognitionIndex,:,:,:), ...
        NumSessions,NumDirections,NumFeatures), ...
        [3,1,2]);
    
    ConsistencyRows = cell(20,5);
    
    Row = 0;
    
    for f = 1:NumFeatures
    
        for d = 1:NumDirections
    
            if ~FeatureDirectionValid(d,f)
    
                continue;
            end
    
            Row = Row+1;
    
            ConsistencyRows(Row,:) = { ...
                string(FeatureLabels{f}), ...
                d, ...
                CurveSpearman(CognitionIndex,d,f), ...
                CurveMAD(CognitionIndex,d,f), ...
                CurveBias(CognitionIndex,d,f)};
        end
    end
    
    CurveConsistency = cell2table(ConsistencyRows, ...
        'VariableNames',{ ...
        'Feature', ...
        'Direction', ...
        'SpearmanRho', ...
        'MeanAbsoluteDifference', ...
        'BiasREST2MinusREST1'});
    
    
    %% 9.2. Supplementary behavioral summaries
    
    % The historical supplementary summary explicitly
    % converts prediction arrays to double precision.
    
    Summary = LocalBehavioralSummary( ...
        double(R2),KValues,SpectralFractions, ...
        FeatureLabels,FeatureIsJoint,ValidSupport, ...
        CognitionIndex,ProcessingSpeedIndex,KernelPairs);
    
    
    
    %% 10. Assemble output structure
    
    
    %% 10.1. Analysis metadata
    
    Metadata = struct();
    
    Metadata.FormatVersion = 1;
    
    Metadata.Layer = 7;
    
    Metadata.LayerName = 'Output feature representation';
    
    Metadata.PredictionMetric = 'R2';
    
    Metadata.PrimaryFactor = 'Cognition';
    
    Metadata.NumConfigurations = NumFeatures;
    
    Metadata.NumDirectionSpecificConfigurations = ...
        numel(DirectionSpecificIndices);
    
    Metadata.NumJointConfigurations = ...
        numel(JointFeatureIndices);
    
    Metadata.NumScientificContrasts = ...
        NumScientificContrasts;
    
    Metadata.NumHypotheses = NumHypotheses;
    
    Metadata.NumCrossSessionComparisons = ...
        NumHypotheses/NumSessions;
    
    Metadata.NumKernelPairs = NumKernelPairs;
    
    Metadata.NumDescriptiveKernelComparisons = 12;
    
    Metadata.AtlasScale = 3;
    
    Metadata.IsCortexOnly = true;
    
    Metadata.ReferenceFeature = 'FC';
    
    Metadata.IntegrationConvention = ...
        'Actual spectral fractions on matched support';
    
    Metadata.PredictionIntegrationPrecision = ...
        PredictionPrecision;
    
    Metadata.ContrastPrecision = 'double';
    
    Metadata.SummaryPrecision = 'double';
    
    Metadata.StructuralMissingnessVerified = true;
    
    Metadata.SingleArchive = true;
    
    Metadata.Alpha = Alpha;
    
    Metadata.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    
    %% 10.2. Spectral support metadata
    
    SpectralSupport = struct();
    
    SpectralSupport.FullIndices = FullIndices;
    
    SpectralSupport.RestrictedIndices = ...
        RestrictedIndices;
    
    SpectralSupport.FullSpectralFractions = ...
        FullSpectralFractions;
    
    SpectralSupport.RestrictedSpectralFractions = ...
        RestrictedSpectralFractions;
    
    SpectralSupport.FullIntegrationBounds = ...
        FullIntegrationBounds;
    
    SpectralSupport.RestrictedIntegrationBounds = ...
        RestrictedIntegrationBounds;
    
    SpectralSupport.FullIntegrationRange = ...
        diff(FullIntegrationBounds);
    
    SpectralSupport.RestrictedIntegrationRange = ...
        diff(RestrictedIntegrationBounds);
    
    SpectralSupport.NumFullCutoffs = NumFullCutoffs;
    
    SpectralSupport.NumRestrictedCutoffs = ...
        NumRestrictedCutoffs;
    
    
    %% 10.3. Archive information
    
    ArchiveInfo = Info.ArchiveA;
    
    ArchiveInfo.FeatureLabels = FeatureLabels;
    
    ArchiveInfo.FeatureDimension = FeatureDimension;
    
    ArchiveInfo.FeatureIsJoint = FeatureIsJoint;
    
    ArchiveInfo.FeatureIsCosine = FeatureIsCosine;
    
    ArchiveInfo.JointDirectionIndex = ...
        JointDirectionIndex;
    
    
    %% 10.4. Main output
    
    Stats = struct();
    
    Stats.Metadata = Metadata;
    
    Stats.FeatureLabels = FeatureLabels;
    
    Stats.FeatureDimension = FeatureDimension;
    
    Stats.FeatureIsJoint = FeatureIsJoint;
    
    Stats.FeatureIsCosine = FeatureIsCosine;
    
    Stats.ConfigurationMetadata = ConfigurationMetadata;
    
    Stats.ReferenceIndex = ReferenceIndex;
    
    Stats.DirectionSpecificIndices = ...
        DirectionSpecificIndices;
    
    Stats.JointFeatureIndices = JointFeatureIndices;
    
    Stats.JointDirectionIndex = JointDirectionIndex;
    
    Stats.ContrastIndices = ContrastIndices;
    
    Stats.KernelPairs = KernelPairs;
    
    Stats.NumRegions = NumRegions;
    
    Stats.FactorNames = Info.FactorNames;
    
    Stats.SessionNames = Info.SessionNames;
    
    Stats.DirectionNames = Info.DirectionNames;
    
    Stats.SubjectIndices = Info.SubjectIndices;
    
    Stats.KValues = KValues;
    
    Stats.SpectralFractions = SpectralFractions;
    
    Stats.SpectralSupport = SpectralSupport;
    
    Stats.ValidSupport = ValidSupport;
    
    Stats.FeatureNumCutoffs = FeatureNumCutoffs;
    
    Stats.FeatureDirectionValid = FeatureDirectionValid;
    
    Stats.StructuralMissingness = StructuralMissingness;
    
    Stats.ArchiveInfo = ArchiveInfo;
    
    Stats.AUC = AUC;
    
    Stats.MeanAUC = MeanAUC;
    
    Stats.MeanCurves = MeanCurves;
    
    Stats.ReferenceAUCFull = ReferenceAUCFull;
    
    Stats.ReferenceAUCRestricted = ...
        ReferenceAUCRestricted;
    
    Stats.MeanReferenceAUCFull = MeanReferenceAUCFull;
    
    Stats.MeanReferenceAUCRestricted = ...
        MeanReferenceAUCRestricted;
    
    Stats.CurveSpearman = CurveSpearman;
    
    Stats.CurvePearson = CurvePearson;
    
    Stats.CurveMAD = CurveMAD;
    
    Stats.CurveBias = CurveBias;
    
    Stats.ComparisonNames = ComparisonNames;
    
    Stats.ContrastMetadata = ContrastMetadata;
    
    Stats.ContrastDifferences = ContrastDifferences;
    
    Stats.ContrastEffectREST1 = ContrastEffectREST1;
    
    Stats.ContrastEffectREST2 = ContrastEffectREST2;
    
    Stats.ContrastSameSign = ContrastSameSign;
    
    Stats.Tests = Tests;
    
    Stats.CrossSessionFindings = CrossSessionFindings;
    
    Stats.KernelAUCDifferences = KernelAUCDifferences;
    
    Stats.MeanKernelAUCDifferences = ...
        MeanKernelAUCDifferences;
    
    Stats.KernelDifferences = KernelDifferences;
    
    Stats.AUCMeans = AUCMeans;
    
    Stats.CurveConsistency = CurveConsistency;
    
    Stats.Summary = Summary;
    
    Stats.Resampling = Info.CorrectionInfo;
    
    Stats.TestTrainRatio = ...
        Info.CorrectionInfo.MeanTestTrainRatio;
    
    Stats.CorrectionFactor = Info.Correction;
    
    Stats.Alpha = Alpha;
    
    Stats.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    
    %% 10.5. Interpretation notes
    
    Stats.Notes = { ...
        ['Primary inference concerns Cognition and uses ', ...
        'one Holm family of 48 hypotheses.']; ...
        ['Direction-specific features and their FC ', ...
        'references use the complete spectral support.']; ...
        ['Joint features and their FC references use ', ...
        'the restricted spectral support K <= 215.']; ...
        ['Joint-feature contrast directions identify ', ...
        'the FC reference direction.']; ...
        ['Structurally undefined entries are preserved ', ...
        'as NaN and are not imputed.']; ...
        ['Primary integration and curve averaging ', ...
        'preserve native prediction precision.']; ...
        ['Inferential AUC subtraction is performed ', ...
        'in double precision.']; ...
        ['Supplementary behavioral summaries use ', ...
        'double-precision prediction arrays.']; ...
        ['Pearson-versus-cosine differences remain ', ...
        'descriptive only.']; ...
        ['No global feature-ranking statistic is ', ...
        'computed across heterogeneous supports.']; ...
        ['Corrected resampled t-tests remain approximate ', ...
        'for repeated overlapping partitions.']; ...
        ['REST1 and REST2 share participants and do not ', ...
        'constitute independent cohort replication.']};
end



%% Local function: Historical behavioral summaries

function Summary = LocalBehavioralSummary( ...
    R2,KValues,SpectralFractions, ...
    FeatureLabels,FeatureIsJoint,ValidSupport, ...
    CognitionIndex,ProcessingSpeedIndex,KernelPairs)
    % Reproduce the descriptive summaries of the historical
    % Paper3_SummarizeLayer7 function.
    %
    % Prediction arrays are supplied in double precision.
    

    
    %% A. Initialize summary tables
    
    NumFeatures = numel(FeatureLabels);
    
    NumSplits = size(R2,2);
    
    NumSessions = size(R2,4);
    
    NumDirections = size(R2,5);
    
    CognitionRows = cell(40,8);
    
    ProcessingSpeedRows = cell(40,9);
    
    CrossSessionRows = cell(20,6);
    
    KernelRows = cell(12,6);
    
    BehaviorRow = 0;
    
    CrossSessionRow = 0;
    

    
    %% B. Behavioral and cross-session summaries
    
    for f = 1:NumFeatures
    
        IsJoint = FeatureIsJoint(f);
    
        for d = 1:NumDirections
    
            Indices = find(ValidSupport(:,d,f));
    
            if isempty(Indices)
    
                continue;
            end
    
            X = SpectralFractions(Indices);
    
            CurrentK = KValues(Indices);
    
            NumCutoffs = numel(Indices);
    
            for s = 1:NumSessions
    
                BehaviorRow = BehaviorRow+1;
    
                % Cognition.
                Y = reshape( ...
                    R2(Indices,:,CognitionIndex,s,d,f), ...
                    NumCutoffs,NumSplits);
    
                CurrentAUC = ...
                    GSPTB_ComputeNormalizedAUC(X,Y,1);
    
                Curve = mean(Y,2);
    
                [Peak,PeakIndex] = max(Curve);
    
                CognitionRows(BehaviorRow,:) = { ...
                    string(FeatureLabels{f}), ...
                    IsJoint, ...
                    s, ...
                    d, ...
                    mean(CurrentAUC), ...
                    Peak, ...
                    CurrentK(PeakIndex), ...
                    X(PeakIndex)};
    
                % Processing Speed.
                Y = reshape( ...
                    R2(Indices,:,ProcessingSpeedIndex,s,d,f), ...
                    NumCutoffs,NumSplits);
    
                Curve = mean(Y,2);
    
                [Peak,PeakIndex] = max(Curve);
    
                NumPositive = nnz(Curve > 0);
    
                ProcessingSpeedRows(BehaviorRow,:) = { ...
                    string(FeatureLabels{f}), ...
                    IsJoint, ...
                    s, ...
                    d, ...
                    Peak, ...
                    CurrentK(PeakIndex), ...
                    X(PeakIndex), ...
                    NumPositive, ...
                    NumPositive/NumCutoffs};
            end
    
            % Cross-session Cognition curve agreement.
            Y1 = mean(reshape( ...
                R2(Indices,:,CognitionIndex,1,d,f), ...
                NumCutoffs,NumSplits),2);
    
            Y2 = mean(reshape( ...
                R2(Indices,:,CognitionIndex,2,d,f), ...
                NumCutoffs,NumSplits),2);
    
            Agreement = Paper3_ComputeCurveConsistency( ...
                X,Y1,Y2);
    
            CrossSessionRow = CrossSessionRow+1;
    
            CrossSessionRows(CrossSessionRow,:) = { ...
                string(FeatureLabels{f}), ...
                IsJoint, ...
                d, ...
                Agreement.SpearmanRho, ...
                Agreement.MeanAbsoluteDifference, ...
                Agreement.BiasREST2MinusREST1};
        end
    end
    
    assert(BehaviorRow == 40 && CrossSessionRow == 20, ...
        'Unexpected behavioral summary dimensions.');
    

    
    %% C. Historical kernel-difference summary
    
    % Unlike the primary statistical script, the historical
    % supplementary summary integrates the difference between
    % prediction curves, after conversion to double precision.
    
    KernelRow = 0;
    
    for p = 1:size(KernelPairs,1)
    
        PearsonIndex = KernelPairs(p,1);
    
        CosineIndex = KernelPairs(p,2);
    
        IsJoint = FeatureIsJoint(PearsonIndex);
    
        for s = 1:NumSessions
    
            for d = 1:NumDirections
    
                Indices = find( ...
                    ValidSupport(:,d,PearsonIndex));
    
                if isempty(Indices)
    
                    continue;
                end
    
                X = SpectralFractions(Indices);
    
                NumCutoffs = numel(Indices);
    
                YPearson = reshape( ...
                    R2(Indices,:,CognitionIndex,s,d, ...
                    PearsonIndex), ...
                    NumCutoffs,NumSplits);
    
                YCosine = reshape( ...
                    R2(Indices,:,CognitionIndex,s,d, ...
                    CosineIndex), ...
                    NumCutoffs,NumSplits);
    
                DifferenceAUC = ...
                    GSPTB_ComputeNormalizedAUC( ...
                    X,YCosine-YPearson,1);
    
                KernelRow = KernelRow+1;
    
                KernelRows(KernelRow,:) = { ...
                    string(FeatureLabels{PearsonIndex}), ...
                    string(FeatureLabels{CosineIndex}), ...
                    IsJoint, ...
                    s, ...
                    d, ...
                    mean(DifferenceAUC)};
            end
        end
    end
    
    assert(KernelRow == 12, ...
        'Unexpected kernel summary dimensions.');
    
    
    
    %% D. Assemble summary structure
    
    Summary = struct();
    
    Summary.BehaviorCognition = cell2table( ...
        CognitionRows,'VariableNames',{ ...
        'Feature', ...
        'Joint', ...
        'Session', ...
        'Direction', ...
        'AUC', ...
        'MaxR2', ...
        'KAtMax', ...
        'FractionAtMax'});
    
    Summary.BehaviorProcessingSpeed = cell2table( ...
        ProcessingSpeedRows,'VariableNames',{ ...
        'Feature', ...
        'Joint', ...
        'Session', ...
        'Direction', ...
        'MaxR2', ...
        'KAtMax', ...
        'FractionAtMax', ...
        'NumPositive', ...
        'FracPositive'});
    
    Summary.CrossSession = cell2table( ...
        CrossSessionRows,'VariableNames',{ ...
        'Feature', ...
        'Joint', ...
        'Direction', ...
        'Spearman', ...
        'MAD', ...
        'Bias'});
    
    Summary.KernelDifferences = cell2table( ...
        KernelRows,'VariableNames',{ ...
        'PearsonFeature', ...
        'CosineFeature', ...
        'Joint', ...
        'Session', ...
        'Direction', ...
        'CosineMinusPearsonAUC'});
end