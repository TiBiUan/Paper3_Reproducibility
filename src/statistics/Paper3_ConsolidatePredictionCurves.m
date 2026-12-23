function Out = Paper3_ConsolidatePredictionCurves( ...
    LayerStats,NumSpectralPositions,ReferenceTolerance)
% Paper3_ConsolidatePredictionCurves
%
% Syntax
% ------
%   Out = Paper3_ConsolidatePredictionCurves(LayerStats)
%
%   Out = Paper3_ConsolidatePredictionCurves( ...
%       LayerStats,NumSpectralPositions)
%
%   Out = Paper3_ConsolidatePredictionCurves( ...
%       LayerStats,NumSpectralPositions,ReferenceTolerance)
%
% Description
% -----------
%   Consolidate Cognition prediction curves across the
%   seven methodological layers of Paper 3.
%
%   Repeated methodological references evaluated on
%   identical native spectral grids are excluded.
%   The Layer 1 and Layer 2 references are retained
%   because they use distinct native spectral grids.
%   Distinct methodological configurations are retained
%   even when their prediction curves are identical.
%
%   Joint Layer 7 features are excluded because they
%   do not define independent low- and high-pass curves.
%
%   Retained curves are linearly interpolated onto a
%   uniformly spaced grid within their common actual
%   spectral support, without extrapolation.
%
% Inputs
% ------
%   LayerStats
%       Cell vector containing the seven validated
%       layer-specific statistical outputs, in layer
%       order.
%
%   NumSpectralPositions
%       Number of uniformly spaced spectral positions
%       in the harmonized grid. Default: 100.
%
%   ReferenceTolerance
%       Absolute tolerance for repeated reference curve
%       comparisons at shared native spectral positions.
%       Default: 1e-6.
%
% Outputs
% -------
%   Out
%       Structure containing native prediction curves,
%       configuration identities, exclusion provenance,
%       harmonized curves, reference comparisons and
%       interpolation diagnostics.
%
%       Out.Curves has dimensions:
%
%           [NumSpectralPositions,56,2,2]
%
%       corresponding to spectral position,
%       configuration, session and filtering direction.
%
% Notes
% -----
%   - The original metadata consolidation commands
%     are unavailable.
%   - This function establishes a new reproducible
%     consolidation convention for the revised paper.
%   - Actual rather than nominal spectral fractions
%     are used throughout.
%   - The common reference is retained from Layer 2.
%   - Optional Layer 3 extensions are not included.
%   - Diffusion alpha=0 and shuffled harmonics remain
%     distinct methodological configurations.
%   - All interpolation is performed in double.
%   - No inferential statistical tests are performed.
%   - The Layer 1 and Layer 2 canonical references
%     are retained on their respective native grids.
%   - Layer 2 serves as the primary reference for
%     native-grid agreement checks.
%
% Dependencies
% ------------
%   MATLAB built-in functions.
%
% See also
% --------
%   Paper3_StatisticsLayer1
%   Paper3_StatisticsLayer2
%   Paper3_StatisticsLayer3
%   Paper3_StatisticsLayer4
%   Paper3_StatisticsLayer5
%   Paper3_StatisticsLayer6
%   Paper3_StatisticsLayer7
%   Paper3_EmbedPredictionCurves



    %% 1. Input validation and defaults

    if nargin < 2 || isempty(NumSpectralPositions)

        NumSpectralPositions = 100;
    end

    if nargin < 3 || isempty(ReferenceTolerance)

        ReferenceTolerance = 1e-6;
    end

    validateattributes(NumSpectralPositions, ...
        {'numeric'}, ...
        {'real','finite','scalar','integer','>=',2});

    validateattributes(ReferenceTolerance, ...
        {'numeric'}, ...
        {'real','finite','scalar','nonnegative'});

    NumSpectralPositions = double(NumSpectralPositions);

    ReferenceTolerance = double(ReferenceTolerance);

    CoordinateTolerance = 1e-12;

    assert(iscell(LayerStats) && ...
        isvector(LayerStats) && numel(LayerStats) == 7, ...
        'LayerStats must contain seven statistical outputs.');

    LayerStats = reshape(LayerStats,1,[]);

    ExpectedCounts = [8,5,4,25,7,5,13];

    ExpectedRegions = [ ...
         68,126; ...
        114,172; ...
        216,274; ...
        446,504];

    NumCandidates = sum(ExpectedCounts);

    NumSessions = 2;

    NumDirections = 2;

    TargetName = 'Cognition';

    SessionNames = {'REST1','REST2'};

    DirectionNames = {'low','high'};

    LayerNames = { ...
        'Atlas resolution and coverage', ...
        'Structural connectivity properties', ...
        'Harmonic basis construction', ...
        'Affinity graph construction', ...
        'Graph shift operators', ...
        'Spectral filtering', ...
        'Output feature representation'};



    %% 2. Validate shared statistical metadata

    RequiredFields = { ...
        'Metadata','FactorNames','SessionNames', ...
        'DirectionNames','SubjectIndices', ...
        'Resampling','NumRegions'};

    TargetIndices = zeros(1,7);

    for l = 1:7

        Current = LayerStats{l};

        assert(isstruct(Current) && isscalar(Current), ...
            'Each layer output must be a scalar structure.');

        assert(all(isfield(Current,RequiredFields)), ...
            'Missing statistical fields in Layer %d.',l);

        assert(Current.Metadata.Layer == l, ...
            'Incorrect layer identity at position %d.',l);

        assert(Current.Metadata.FormatVersion == 1, ...
            'Unsupported statistical format in Layer %d.',l);

        Factors = string(Current.FactorNames(:));

        assert(numel(Factors) == 4 && ...
            numel(unique(Factors)) == 4, ...
            'Invalid behavioral factor metadata.');

        Target = find(Factors == TargetName);

        assert(isscalar(Target), ...
            'Cognition must occur exactly once.');

        TargetIndices(l) = Target;

        assert(isequal( ...
            string(Current.SessionNames(:)), ...
            string(SessionNames(:))), ...
            'Unexpected session order in Layer %d.',l);

        assert(isequal( ...
            string(Current.DirectionNames(:)), ...
            string(DirectionNames(:))), ...
            'Unexpected direction order in Layer %d.',l);

        Subjects = double(Current.SubjectIndices(:));

        assert(~isempty(Subjects) && ...
            all(isfinite(Subjects)) && ...
            all(Subjects > 0) && ...
            all(Subjects == round(Subjects)) && ...
            numel(unique(Subjects)) == numel(Subjects), ...
            'Invalid participant identities.');

        Resampling = Current.Resampling;

        assert(all(isfield(Resampling, ...
            {'NumSplits','NumTrain','NumTest'})), ...
            'Missing resampling metadata.');

        if l == 1

            SubjectIndices = Subjects;

            ReferenceResampling = Resampling;

            ReferenceFactors = sort(Factors);

        else

            assert(isequal(Subjects,SubjectIndices), ...
                'Participant identities or order differ.');

            assert(isequal(sort(Factors),ReferenceFactors), ...
                'Behavioral factor identities differ.');

            assert(isequal( ...
                Resampling.NumTrain(:), ...
                ReferenceResampling.NumTrain(:)) && ...
                isequal( ...
                Resampling.NumTest(:), ...
                ReferenceResampling.NumTest(:)) && ...
                Resampling.NumSplits == ...
                ReferenceResampling.NumSplits, ...
                'Resampling sizes differ across layers.');
        end
    end



    %% 3. Initialize candidate configuration inventory

    CandidateIndex = (1:NumCandidates)';

    Layer = zeros(NumCandidates,1);

    LayerName = strings(NumCandidates,1);

    SourceIndex = zeros(NumCandidates,1);

    Label = strings(NumCandidates,1);

    ConfigurationID = strings(NumCandidates,1);

    DirectionType = repmat("direction-specific", ...
        NumCandidates,1);

    IsReferenceEquivalent = false(NumCandidates,1);

    IsBaseline = false(NumCandidates,1);

    IsRetained = true(NumCandidates,1);

    ExclusionReason = strings(NumCandidates,1);

    AtlasScale = repmat(3,NumCandidates,1);

    IsCortexOnly = true(NumCandidates,1);

    NumRegions = repmat(216,NumCandidates,1);

    NumNativePositions = zeros(NumCandidates,1);

    NativeMinimum = nan(NumCandidates,1);

    NativeMaximum = nan(NumCandidates,1);

    NativePrecision = strings(NumCandidates,1);

    NativeCurves = cell(NumCandidates,1);

    NativeSpectralFractions = cell(NumCandidates,1);

    NativeKValues = cell(NumCandidates,1);

    ReferenceCandidates = zeros(7,1);

    c = 0;



    %% 4. Extract native prediction curves

    for l = 1:7

        Current = LayerStats{l};

        Cog = TargetIndices(l);

        C = ExpectedCounts(l);


        %% 4.1. Identify configurations and references

        switch l

            case 1

                assert(isequal(size(Current.Curves),[4,2]));

                assert(isequal( ...
                    size(Current.ConfigurationNames),[4,2]));

                assert(isequal( ...
                    Current.NumRegions,ExpectedRegions));

                Names = Current.ConfigurationNames(:);

                ReferenceLocalIndex = 3;

                Joint = false(C,1);

            case 2

                Names = Current.ConfigurationNames(:);

                ReferenceLocalIndex = Current.BaselineIndex;

                assert(ReferenceLocalIndex == 2);

                assert(strcmp(Names{ReferenceLocalIndex}, ...
                    'NormalizedFiberDensity'));

                Joint = false(C,1);

            case 3

                Names = Current.ConfigurationNames(:);

                ReferenceLocalIndex = Current.BaselineIndex;

                assert(ReferenceLocalIndex == 1);

                assert(strcmp(Names{ReferenceLocalIndex}, ...
                    'Individualized'));

                Joint = false(C,1);

            case {4,5,6}

                Names = Current.ConfigurationNames(:);

                ReferenceLocalIndex = Current.ReferenceIndex;

                assert(ReferenceLocalIndex == 1);

                Joint = false(C,1);

            case 7

                Names = Current.FeatureLabels(:);

                ReferenceLocalIndex = Current.ReferenceIndex;

                assert(ReferenceLocalIndex == 1);

                assert(strcmp(Names{ReferenceLocalIndex}, ...
                    'FC'));

                Joint = Current.FeatureIsJoint(:);

                assert(islogical(Joint) && numel(Joint) == C);

                assert(isequal(Joint, ...
                    [false(7,1);true(6,1)]));
        end

        assert(numel(Names) == C);

        assert(numel(unique(string(Names))) == C);

        assert(all(strlength(string(Names)) > 0));


        %% 4.2. Extract each configuration

        for p = 1:C

            c = c+1;

            Layer(c) = l;

            LayerName(c) = string(LayerNames{l});

            SourceIndex(c) = p;

            Label(c) = string(Names{p});

            ConfigurationID(c) = string(sprintf( ...
                'L%d_C%02d',l,p));

            if l == 1

                [sc,v] = ind2sub([4,2],p);

                Entry = Current.Curves{sc,v};

                AtlasScale(c) = sc;

                IsCortexOnly(c) = v == 1;

                NumRegions(c) = ExpectedRegions(sc,v);

                assert(Entry.numRegions == NumRegions(c));

                X = double(Entry.realizedFraction(:));

                K = double(Entry.KValues(:));

                Y = Entry.meanR2(:,Cog,:,:);

            else

                assert(Current.NumRegions == 216);

                X = double(Current.SpectralFractions(:));

                K = double(Current.KValues(:));

                Y = Current.MeanCurves(:,Cog,:,:,p);
            end

            NativePrecision(c) = string(class(Y));

            assert(isa(Y,'double') || isa(Y,'single'));

            assert(isreal(Y));

            NK = numel(X);

            assert(NK >= 2);

            assert(numel(K) == NK);

            assert(all(isfinite(X)));

            assert(all(isfinite(K)));

            assert(all(K == round(K)));

            assert(all(K >= 1 & K <= NumRegions(c)));

            assert(all(diff(K) > 0));

            assert(all(diff(X) > 0));

            assert(all(abs(X-K/NumRegions(c)) <= ...
                CoordinateTolerance), ...
                'Inconsistent actual spectral coordinates.');

            assert(numel(Y) == ...
                NK*NumSessions*NumDirections);

            Y = reshape(double(Y), ...
                NK,NumSessions,NumDirections);

            if Joint(p)

                DirectionType(c) = "joint";

                IsRetained(c) = false;

                ExclusionReason(c) = "JointFeature";

                assert(all(isfinite(Y(1:end-1,:,1)), ...
                    'all'));

                assert(all(isnan(Y(end,:,1)),'all'));

                assert(all(isnan(Y(:,:,2)),'all'));

            else

                assert(all(isfinite(Y(:))), ...
                    'Nonfinite direction-specific curves.');
            end

            NativeCurves{c} = Y;

            NativeSpectralFractions{c} = X;

            NativeKValues{c} = K;

            NumNativePositions(c) = NK;

            NativeMinimum(c) = X(1);

            NativeMaximum(c) = X(end);


            %% 4.3. Record repeated reference identities

            if p == ReferenceLocalIndex

                IsReferenceEquivalent(c) = true;

                ReferenceCandidates(l) = c;

                if ismember(l,[1,2])

                    IsBaseline(c) = true;

                else

                    IsRetained(c) = false;

                    ExclusionReason(c) = ...
                        "RepeatedReference";
                end
            end
        end
    end

    assert(c == NumCandidates);

    assert(nnz(IsReferenceEquivalent) == 7);

    assert(nnz(IsBaseline) == 2);
    
    assert(nnz(IsRetained) == 56);
    
    assert(nnz(ExclusionReason == "RepeatedReference") == 5);
    
    assert(nnz(ExclusionReason == "JointFeature") == 6);
    
    BaselineCandidateIndices = find(IsBaseline);
    
    assert(isequal(BaselineCandidateIndices, ...
        ReferenceCandidates(1:2)));
    
    % Retain Layer 2 as the primary reference for
    % native-grid agreement checks.
    
    ReferenceCandidateIndex = ReferenceCandidates(2);



    %% 5. Verify repeated reference curves

    ReferenceX = ...
        NativeSpectralFractions{ReferenceCandidateIndex};

    ReferenceK = ...
        NativeKValues{ReferenceCandidateIndex};

    ReferenceY = NativeCurves{ReferenceCandidateIndex};

    NumSharedPositions = zeros(7,1);

    MaxAbsoluteDifference = nan(7,1);

    MeanAbsoluteDifference = nan(7,1);

    MaxDifferenceBySessionDirection = nan(7,2,2);

    IdenticalNativeGrid = false(7,1);

    ReferenceAgreement = false(7,1);

    for l = 1:7

        p = ReferenceCandidates(l);

        X = NativeSpectralFractions{p};

        K = NativeKValues{p};

        Y = NativeCurves{p};

        assert(NumRegions(p) == 216);

        assert(IsCortexOnly(p));

        assert(AtlasScale(p) == 3);

        [SharedK,IA,IB] = intersect(K,ReferenceK);

        NumSharedPositions(l) = numel(SharedK);

        assert(NumSharedPositions(l) >= 2, ...
            'Insufficient shared reference cutoffs.');

        assert(all(abs(X(IA)-ReferenceX(IB)) <= ...
            CoordinateTolerance));

        IdenticalNativeGrid(l) = isequal(K,ReferenceK);

        if l >= 2

            assert(IdenticalNativeGrid(l), ...
                'Dense reference spectral grids differ.');
        end

        Difference = abs(Y(IA,:,:)-ReferenceY(IB,:,:));

        MaxAbsoluteDifference(l) = max(Difference(:));

        MeanAbsoluteDifference(l) = mean(Difference(:));

        MaxDifferenceBySessionDirection(l,:,:) = ...
            max(Difference,[],1);

        ReferenceAgreement(l) = ...
            MaxAbsoluteDifference(l) <= ReferenceTolerance;

        assert(ReferenceAgreement(l), ...
            ['Layer %d reference differs from Layer 2 ', ...
             'by %.12g, exceeding tolerance %.12g.'], ...
            l,MaxAbsoluteDifference(l),ReferenceTolerance);
    end

    assert(~IdenticalNativeGrid(1), ...
    ['The Layer 1 and Layer 2 reference grids ', ...
     'are unexpectedly identical.']);

    ReferenceVerification = table( ...
        (1:7)',ReferenceCandidates, ...
        NumSharedPositions,IdenticalNativeGrid, ...
        MaxAbsoluteDifference,MeanAbsoluteDifference, ...
        ReferenceAgreement, ...
        'VariableNames',{ ...
        'Layer','CandidateIndex','NumSharedPositions', ...
        'IdenticalNativeGrid','MaxAbsoluteDifference', ...
        'MeanAbsoluteDifference','Agreement'});



    %% 6. Construct configuration metadata

    AllConfigurationMetadata = table( ...
        CandidateIndex,Layer,LayerName,SourceIndex, ...
        Label,ConfigurationID,DirectionType, ...
        IsReferenceEquivalent,IsBaseline,IsRetained, ...
        ExclusionReason,AtlasScale,IsCortexOnly, ...
        NumRegions,NumNativePositions, ...
        NativeMinimum,NativeMaximum,NativePrecision);

    RetainedIndices = find(IsRetained);

    ExcludedIndices = find(~IsRetained);

    ConfigurationMetadata = ...
        AllConfigurationMetadata(RetainedIndices,:);

    NumConfigurations = numel(RetainedIndices);

    ConfigurationMetadata.ConfigurationIndex = ...
        (1:NumConfigurations)';

    BaselineIndices = find(ConfigurationMetadata.IsBaseline);

    assert(numel(BaselineIndices) == 2);
    
    assert(isequal(ConfigurationMetadata.Layer(BaselineIndices), ...
        [1;2]));
    
    ReferenceIndex = find( ...
        ConfigurationMetadata.CandidateIndex == ...
        ReferenceCandidateIndex);
    
    assert(isscalar(ReferenceIndex));
    
    assert(ismember(ReferenceIndex,BaselineIndices));



    %% 7. Determine common actual spectral support

    LowerBound = max(NativeMinimum(RetainedIndices));

    UpperBound = min(NativeMaximum(RetainedIndices));

    assert(isfinite(LowerBound) && isfinite(UpperBound));

    assert(UpperBound > LowerBound, ...
        'Retained curves have no common spectral interval.');

    SpectralFractions = linspace( ...
        LowerBound,UpperBound,NumSpectralPositions)';

    assert(all(diff(SpectralFractions) > 0));



    %% 8. Interpolate prediction curves

    Curves = nan( ...
        NumSpectralPositions,NumConfigurations, ...
        NumSessions,NumDirections);

    NumCoincidentPositions = zeros(NumConfigurations,1);

    MaxCoincidentError = nan(NumConfigurations,1);

    MaxNativeReconstructionError = ...
        zeros(NumConfigurations,1);

    LowerSupportExcluded = zeros(NumConfigurations,1);

    UpperSupportExcluded = zeros(NumConfigurations,1);

    for p = 1:NumConfigurations

        Candidate = RetainedIndices(p);

        X = NativeSpectralFractions{Candidate};

        Y = NativeCurves{Candidate};

        NK = numel(X);

        assert(SpectralFractions(1) >= X(1));

        assert(SpectralFractions(end) <= X(end));

        Y2D = reshape(Y,NK,[]);

        Interpolated = interp1( ...
            X,Y2D,SpectralFractions,'linear');

        assert(all(isfinite(Interpolated(:))), ...
            'Interpolation produced nonfinite values.');

        Curves(:,p,:,:) = reshape(Interpolated, ...
            NumSpectralPositions,1, ...
            NumSessions,NumDirections);


        %% 8.1. Native-grid interpolation check

        Reconstructed = interp1(X,Y2D,X,'linear');

        Difference = abs(Reconstructed-Y2D);

        MaxNativeReconstructionError(p) = ...
            max(Difference(:));

        assert(MaxNativeReconstructionError(p) <= ...
            CoordinateTolerance, ...
            'Native-grid interpolation reconstruction failed.');


        %% 8.2. Coincident spectral positions

        [Found,NativeLocation] = ...
            ismember(SpectralFractions,X);

        NumCoincidentPositions(p) = nnz(Found);

        if any(Found)

            Difference = abs( ...
                Interpolated(Found,:)- ...
                Y2D(NativeLocation(Found),:));

            MaxCoincidentError(p) = max(Difference(:));

            assert(MaxCoincidentError(p) <= ...
                CoordinateTolerance);
        end


        %% 8.3. Spectral support excluded by harmonization

        LowerSupportExcluded(p) = LowerBound-X(1);

        UpperSupportExcluded(p) = X(end)-UpperBound;
    end

    InterpolationDiagnostics = table( ...
        (1:NumConfigurations)',RetainedIndices, ...
        NumCoincidentPositions,MaxCoincidentError, ...
        MaxNativeReconstructionError, ...
        LowerSupportExcluded,UpperSupportExcluded, ...
        'VariableNames',{ ...
        'ConfigurationIndex','CandidateIndex', ...
        'NumCoincidentPositions','MaxCoincidentError', ...
        'MaxNativeReconstructionError', ...
        'LowerSupportExcluded','UpperSupportExcluded'});



    %% 9. Consolidation metadata

    Metadata = struct();

    Metadata.FormatVersion = 1;

    Metadata.TargetName = TargetName;

    Metadata.PredictionMetric = 'R2';

    Metadata.NumLayers = 7;

    Metadata.NumCandidates = NumCandidates;

    Metadata.NumConfigurations = NumConfigurations;

    Metadata.NumRepeatedReferences = ...
    nnz(ExclusionReason == "RepeatedReference");

    Metadata.NumBaselines = nnz(IsBaseline);

    Metadata.NumExcludedJointFeatures = 6;

    Metadata.NumSpectralPositions = NumSpectralPositions;

    Metadata.NumSubjects = numel(SubjectIndices);

    Metadata.NumSessions = NumSessions;

    Metadata.NumDirections = NumDirections;

    Metadata.ReferenceLayer = 2;

    Metadata.ReferenceCandidateIndex = ...
        ReferenceCandidateIndex;

    Metadata.ReferenceIndex = ReferenceIndex;

    Metadata.BaselineCandidateIndices = ...
        BaselineCandidateIndices;

    Metadata.BaselineIndices = BaselineIndices;

    Metadata.ReferenceTolerance = ReferenceTolerance;

    Metadata.ReferenceAgreementVerified = ...
        all(ReferenceAgreement);

    Metadata.ReferenceComparison = ...
        'Shared native harmonic cutoffs';

    Metadata.CoordinateTolerance = CoordinateTolerance;

    Metadata.SpectralCoordinate = ...
        'Actual harmonic fraction';

    Metadata.SpectralSupport = ...
        'Intersection of retained native supports';

    Metadata.SpectralBounds = [LowerBound,UpperBound];

    Metadata.SpectralRange = UpperBound-LowerBound;

    Metadata.GridType = 'Uniform';

    Metadata.InterpolationMethod = 'linear';

    Metadata.Extrapolation = false;

    Metadata.InterpolationPrecision = 'double';

    Metadata.DeduplicationMethod = ...
        'Methodological reference identity and native spectral grid';

    Metadata.ConfigurationOrdering = ...
        'Layer and source configuration order';

    Metadata.Layer3ExtensionsIncluded = false;

    Metadata.JointFeaturesIncluded = false;

    Metadata.HistoricalConsolidationRecovered = false;

    Metadata.InferentialTestsPerformed = false;



    %% 10. Assemble output

    Out = struct();

    Out.Metadata = Metadata;

    Out.AllConfigurationMetadata = ...
        AllConfigurationMetadata;

    Out.ConfigurationMetadata = ConfigurationMetadata;

    Out.NumConfigurations = NumConfigurations;

    Out.NumSpectralPositions = NumSpectralPositions;

    Out.SubjectIndices = SubjectIndices;

    Out.TargetName = TargetName;

    Out.SessionNames = SessionNames;

    Out.DirectionNames = DirectionNames;

    Out.Resampling = ReferenceResampling;

    Out.NativeCurves = NativeCurves;

    Out.NativeSpectralFractions = ...
        NativeSpectralFractions;

    Out.NativeKValues = NativeKValues;

    Out.SpectralFractions = SpectralFractions;

    Out.Curves = Curves;

    Out.ReferenceIndex = ReferenceIndex;

    Out.BaselineIndices = BaselineIndices;

    Out.BaselineCandidateIndices = ...
        BaselineCandidateIndices;

    Out.ReferenceCandidateIndex = ...
        ReferenceCandidateIndex;

    Out.ReferenceCandidates = ReferenceCandidates;

    Out.ReferenceVerification = ReferenceVerification;

    Out.ReferenceMaxDifferenceBySessionDirection = ...
        MaxDifferenceBySessionDirection;

    Out.RetainedIndices = RetainedIndices;

    Out.ExcludedIndices = ExcludedIndices;

    Out.InterpolationDiagnostics = ...
        InterpolationDiagnostics;

    Out.Notes = { ...
        ['The historical metadata consolidation ', ...
         'commands were unavailable.']; ...
        ['The present procedure defines a reproducible ', ...
         'consolidation for the revised manuscript.']; ...
        ['Repeated references are compared at shared ', ...
         'native harmonic cutoffs.']; ...
        ['Numerically identical but methodologically ', ...
         'distinct configurations are retained.']; ...
        ['Native curves include excluded configurations ', ...
         'for provenance.']; ...
        ['Joint features retain their native structural ', ...
         'missingness in the candidate inventory.']; ...
        ['Matching resampling sizes does not independently ', ...
         'establish identical participant partitions.']; ...
        ['Interpolation harmonizes sampling but does not ', ...
         'increase native spectral resolution.']; ...
        ['Canonical references evaluated on distinct native ', ...
         'spectral grids are retained separately.']};
end