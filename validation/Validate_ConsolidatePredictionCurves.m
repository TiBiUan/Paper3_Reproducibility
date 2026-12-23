%% Validate_ConsolidatePredictionCurves
%
% Description
% -----------
%   Validate Paper3_ConsolidatePredictionCurves using
%   synthetic statistical outputs for all seven
%   methodological layers.
%
%   Verify configuration selection, exclusion provenance,
%   native curve preservation, actual spectral support,
%   repeated reference consistency, interpolation,
%   numerical precision and invalid-input handling.
%
% Notes
% -----
%   - Synthetic inputs reproduce the statistical
%     interfaces consumed by the production function.
%   - All 67 candidate configurations are represented.
%   - The expected retained inventory contains 55
%     direction-specific methodological configurations.
%   - Independent interpolation does not call interp1.
%   - The historical consolidation commands are
%     unavailable. Historical equivalence is therefore
%     not asserted.
%   - Optional empirical verification requires the
%     seven completed layer-specific statistical outputs.
%
% Dependencies
% ------------
%   Paper3_ConsolidatePredictionCurves



%% 1. Validation settings

if ~exist('ValidationOpts','var')

    clear;
    clc;

    ValidationOpts = struct();
end

if ~isfield(ValidationOpts,'EmpiricalLayerStats')

    ValidationOpts.EmpiricalLayerStats = {};
end

ValidationTimer = tic;

Tol = 1e-12;

ReferenceTolerance = 1e-6;

S = 60;

M = 100;

NumPositions = 100;

ExpectedCounts = [8,5,4,25,7,5,13];

ExpectedRetainedCounts = [7,5,3,24,6,4,6];

ExpectedRegions = [ ...
     68,126; ...
    114,172; ...
    216,274; ...
    446,504];

ExpectedReferenceCandidates = ...
    [3;10;14;18;43;50;55];

ExpectedRepeatedReferences = ...
    [3;14;18;43;50;55];

ExpectedJointFeatures = (62:67)';

ExpectedExcluded = sort([ ...
    ExpectedRepeatedReferences;ExpectedJointFeatures]);

ExpectedRetained = setdiff((1:67)',ExpectedExcluded);

ExpectedReferenceIndex = ...
    find(ExpectedRetained == 10);

ExpectedBounds = [2/68,1];

ExpectedGrid = linspace( ...
    ExpectedBounds(1),ExpectedBounds(2),NumPositions)';

NumMandatory = 15;

NumTests = 16;

Stream = RandStream('mt19937ar','Seed',271828);

TestNames = [ ...
    "Output structure and metadata"; ...
    "Candidate configuration inventory"; ...
    "Configuration selection and exclusion provenance"; ...
    "Native prediction curve preservation"; ...
    "Actual spectral coordinates and common support"; ...
    "Independent reference verification"; ...
    "Independent piecewise-linear interpolation"; ...
    "Analytic interpolation and axis identification"; ...
    "Methodological versus numerical deduplication"; ...
    "Joint-feature exclusion and structural missingness"; ...
    "Spectral grid resolution sensitivity"; ...
    "Behavioral factor ordering invariance"; ...
    "Native and double prediction precision"; ...
    "Reference tolerance and discrepancy detection"; ...
    "Invalid inputs and statistical metadata"; ...
    "Optional empirical verification"];

Report = table( ...
    (1:NumTests)',TestNames, ...
    false(NumTests,1),false(NumTests,1), ...
    zeros(NumTests,1),zeros(NumTests,1), ...
    'VariableNames',{ ...
    'Test','Description','Executed','Passed', ...
    'NumChecks','MaxError'});

NumInvalidRejected = 0;

NumInvalidAttempted = 0;

NumEmpiricalVerified = 0;



%% 2. Generate synthetic statistical outputs

fprintf('Cross-layer prediction curve validation\n');

fprintf('Participants: %d\n',S);

fprintf('Resampling splits: %d\n',M);

fprintf('Candidate configurations: %d\n', ...
    sum(ExpectedCounts));

fprintf('Retained configurations: %d\n', ...
    sum(ExpectedRetainedCounts));

fprintf('Common spectral positions: %d\n',NumPositions);

fprintf('Reference tolerance: %.12g\n\n', ...
    ReferenceTolerance);

InitialTimer = tic;

LayerStats = BuildLayerStats(S,M,'nonlinear');

Out = Paper3_ConsolidatePredictionCurves( ...
    LayerStats,NumPositions,ReferenceTolerance);

InitialAnalysisTime = toc(InitialTimer);

fprintf('Initial generation and consolidation: ');

fprintf('%.4f seconds\n\n',InitialAnalysisTime);



%% 3. Test 1: Output structure and metadata

NumChecks = 0;

MaxError = 0;

RequiredFields = { ...
    'Metadata','AllConfigurationMetadata', ...
    'ConfigurationMetadata','NumConfigurations', ...
    'NumSpectralPositions','SubjectIndices', ...
    'TargetName','SessionNames','DirectionNames', ...
    'Resampling','NativeCurves', ...
    'NativeSpectralFractions','NativeKValues', ...
    'SpectralFractions','Curves','ReferenceIndex', ...
    'ReferenceCandidateIndex','ReferenceCandidates', ...
    'ReferenceVerification', ...
    'ReferenceMaxDifferenceBySessionDirection', ...
    'RetainedIndices','ExcludedIndices', ...
    'InterpolationDiagnostics','Notes'};

assert(isstruct(Out) && isscalar(Out));

assert(all(isfield(Out,RequiredFields)));

NumChecks = NumChecks+1+numel(RequiredFields);

Meta = Out.Metadata;

assert(Meta.FormatVersion == 1);

assert(strcmp(Meta.TargetName,'Cognition'));

assert(strcmp(Meta.PredictionMetric,'R2'));

assert(Meta.NumLayers == 7);

assert(Meta.NumCandidates == 67);

assert(Meta.NumConfigurations == 55);

assert(Meta.NumRepeatedReferences == 6);

assert(Meta.NumExcludedJointFeatures == 6);

assert(Meta.NumSpectralPositions == NumPositions);

assert(Meta.NumSubjects == S);

assert(Meta.NumSessions == 2);

assert(Meta.NumDirections == 2);

assert(Meta.ReferenceLayer == 2);

assert(Meta.ReferenceCandidateIndex == 10);

assert(Meta.ReferenceIndex == ExpectedReferenceIndex);

assert(Meta.ReferenceTolerance == ReferenceTolerance);

assert(Meta.ReferenceAgreementVerified);

assert(strcmp(Meta.ReferenceComparison, ...
    'Shared native harmonic cutoffs'));

assert(strcmp(Meta.SpectralCoordinate, ...
    'Actual harmonic fraction'));

assert(strcmp(Meta.SpectralSupport, ...
    'Intersection of retained native supports'));

assert(strcmp(Meta.GridType,'Uniform'));

assert(strcmp(Meta.InterpolationMethod,'linear'));

assert(~Meta.Extrapolation);

assert(strcmp(Meta.InterpolationPrecision,'double'));

assert(strcmp(Meta.DeduplicationMethod, ...
    'Methodological reference identity'));

assert(strcmp(Meta.ConfigurationOrdering, ...
    'Layer and source configuration order'));

assert(~Meta.Layer3ExtensionsIncluded);

assert(~Meta.JointFeaturesIncluded);

assert(~Meta.HistoricalConsolidationRecovered);

assert(~Meta.InferentialTestsPerformed);

NumChecks = NumChecks+30;

assert(Out.NumConfigurations == 55);

assert(Out.NumSpectralPositions == NumPositions);

assert(strcmp(Out.TargetName,'Cognition'));

assert(isequal(Out.SessionNames,{'REST1','REST2'}));

assert(isequal(Out.DirectionNames,{'low','high'}));

assert(isequal(Out.SubjectIndices, ...
    LayerStats{1}.SubjectIndices(:)));

assert(isequaln(Out.Resampling, ...
    LayerStats{1}.Resampling));

assert(isequal(size(Out.Curves), ...
    [NumPositions,55,2,2]));

assert(isa(Out.Curves,'double'));

assert(all(isfinite(Out.Curves(:))));

assert(isequal(size(Out.NativeCurves),[67,1]));

assert(isequal(size(Out.NativeSpectralFractions), ...
    [67,1]));

assert(isequal(size(Out.NativeKValues),[67,1]));

assert(height(Out.AllConfigurationMetadata) == 67);

assert(height(Out.ConfigurationMetadata) == 55);

assert(height(Out.ReferenceVerification) == 7);

assert(height(Out.InterpolationDiagnostics) == 55);

assert(isequal( ...
    size(Out.ReferenceMaxDifferenceBySessionDirection), ...
    [7,2,2]));

NumChecks = NumChecks+18;

Default = Paper3_ConsolidatePredictionCurves(LayerStats);

assert(isequaln(Default,Out));

NumChecks = NumChecks+1;

Report = RecordPass(Report,1,NumChecks,MaxError);



%% 4. Test 2: Candidate configuration inventory

NumChecks = 0;

MaxError = 0;

T = Out.AllConfigurationMetadata;

assert(isequal(T.CandidateIndex,(1:67)'));

assert(isequal(T.Layer, ...
    repelem((1:7)',ExpectedCounts(:))));

assert(numel(unique(T.ConfigurationID)) == 67);

NumChecks = NumChecks+3;

c = 0;

for l = 1:7

    Names = ExpectedNames(l);

    for p = 1:ExpectedCounts(l)

        c = c+1;

        assert(T.Layer(c) == l);

        assert(T.SourceIndex(c) == p);

        assert(T.Label(c) == string(Names{p}));

        assert(T.ConfigurationID(c) == ...
            string(sprintf('L%d_C%02d',l,p)));

        assert(strlength(T.LayerName(c)) > 0);

        assert(T.NativePrecision(c) == "double");

        NumChecks = NumChecks+6;

        if l == 1

            [sc,v] = ind2sub([4,2],p);

            assert(T.AtlasScale(c) == sc);

            assert(T.IsCortexOnly(c) == (v == 1));

            assert(T.NumRegions(c) == ...
                ExpectedRegions(sc,v));

            assert(T.NumNativePositions(c) == 40);

        else

            assert(T.AtlasScale(c) == 3);

            assert(T.IsCortexOnly(c));

            assert(T.NumRegions(c) == 216);

            assert(T.NumNativePositions(c) == 107);
        end

        NumChecks = NumChecks+4;
    end
end

assert(c == 67);

NumChecks = NumChecks+1;

fprintf('Candidate identities verified: %d\n',c);

Report = RecordPass(Report,2,NumChecks,MaxError);



%% 5. Test 3: Configuration selection and provenance

NumChecks = 0;

MaxError = 0;

T = Out.AllConfigurationMetadata;

Retained = Out.ConfigurationMetadata;

assert(isequal(Out.RetainedIndices,ExpectedRetained));

assert(isequal(Out.ExcludedIndices,ExpectedExcluded));

assert(isequal(find(T.IsRetained),ExpectedRetained));

assert(isequal(find(~T.IsRetained),ExpectedExcluded));

assert(isequal(find(T.IsReferenceEquivalent), ...
    ExpectedReferenceCandidates));

assert(isequal(Out.ReferenceCandidates, ...
    ExpectedReferenceCandidates));

assert(isequal(find(T.IsBaseline),10));

assert(Out.ReferenceCandidateIndex == 10);

assert(Out.ReferenceIndex == ExpectedReferenceIndex);

assert(isequal(find(Retained.IsBaseline), ...
    ExpectedReferenceIndex));

assert(isequal(find(T.ExclusionReason == ...
    "RepeatedReference"),ExpectedRepeatedReferences));

assert(isequal(find(T.ExclusionReason == ...
    "JointFeature"),ExpectedJointFeatures));

assert(all(T.ExclusionReason(T.IsRetained) == ""));

assert(all(Retained.DirectionType == ...
    "direction-specific"));

assert(all(Retained.IsRetained));

assert(isequal(Retained.ConfigurationIndex,(1:55)'));

assert(isequal(Retained.CandidateIndex, ...
    ExpectedRetained));

NumChecks = NumChecks+17;

ExpectedTable = T(ExpectedRetained,:);

ExpectedTable.ConfigurationIndex = (1:55)';

assert(isequaln(Retained,ExpectedTable));

NumChecks = NumChecks+1;

for l = 1:7

    assert(nnz(Retained.Layer == l) == ...
        ExpectedRetainedCounts(l));

    NumChecks = NumChecks+1;
end

assert(nnz(Retained.Label == ...
    "ShuffledIndividual_Realization01") == 1);

assert(nnz(Retained.Layer == 5 & ...
    Retained.SourceIndex == 5) == 1);

NumChecks = NumChecks+2;

fprintf('Repeated references excluded: %d\n', ...
    numel(ExpectedRepeatedReferences));

fprintf('Joint features excluded: %d\n', ...
    numel(ExpectedJointFeatures));

fprintf('Reference candidate index: %d\n', ...
    Out.ReferenceCandidateIndex);

fprintf('Reference retained index: %d\n', ...
    Out.ReferenceIndex);

Report = RecordPass(Report,3,NumChecks,MaxError);



%% 6. Test 4: Native prediction curve preservation

NumChecks = 0;

MaxError = 0;

c = 0;

for l = 1:7

    Current = LayerStats{l};

    Cog = find(strcmp(Current.FactorNames,'Cognition'));

    for p = 1:ExpectedCounts(l)

        c = c+1;

        if l == 1

            [sc,v] = ind2sub([4,2],p);

            Entry = Current.Curves{sc,v};

            X = Entry.realizedFraction(:);

            K = Entry.KValues(:);

            Y = Entry.meanR2(:,Cog,:,:);

        else

            X = Current.SpectralFractions(:);

            K = Current.KValues(:);

            Y = Current.MeanCurves(:,Cog,:,:,p);
        end

        Y = reshape(double(Y),numel(X),2,2);

        [n,e] = CompareNumeric( ...
            Out.NativeCurves{c},Y,0);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            Out.NativeSpectralFractions{c},X,0);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            Out.NativeKValues{c},K,0);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end

assert(c == 67);

NumChecks = NumChecks+1;

fprintf('Native curves preserved for all candidates.\n');

Report = RecordPass(Report,4,NumChecks,MaxError);



%% 7. Test 5: Actual spectral coordinates and support

NumChecks = 0;

MaxError = 0;

T = Out.AllConfigurationMetadata;

Nominal = (0.025:0.025:1)';

for c = 1:67

    R = T.NumRegions(c);

    if T.Layer(c) == 1

        K = max(round(Nominal*R),1);

    else

        K = [5:2:215,216]';
    end

    X = K/R;

    [n,e] = CompareNumeric( ...
        Out.NativeKValues{c},K,0);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        Out.NativeSpectralFractions{c},X,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    assert(T.NativeMinimum(c) == X(1));

    assert(T.NativeMaximum(c) == X(end));

    NumChecks = NumChecks+2;
end

[n,e] = CompareNumeric( ...
    Out.SpectralFractions,ExpectedGrid,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

[n,e] = CompareNumeric( ...
    Out.Metadata.SpectralBounds,ExpectedBounds,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

assert(abs(Out.Metadata.SpectralRange- ...
    diff(ExpectedBounds)) <= Tol);

assert(all(diff(Out.SpectralFractions) > 0));

assert(max(abs(diff(Out.SpectralFractions)- ...
    diff(ExpectedBounds)/(NumPositions-1))) <= Tol);

NumChecks = NumChecks+3;

for p = 1:55

    c = ExpectedRetained(p);

    X = Out.NativeSpectralFractions{c};

    assert(Out.SpectralFractions(1) >= X(1));

    assert(Out.SpectralFractions(end) <= X(end));

    D = Out.InterpolationDiagnostics;

    assert(abs(D.LowerSupportExcluded(p)- ...
        (ExpectedBounds(1)-X(1))) <= Tol);

    assert(abs(D.UpperSupportExcluded(p)- ...
        (X(end)-ExpectedBounds(2))) <= Tol);

    NumChecks = NumChecks+4;
end

% Explicitly distinguish nominal and realized fractions.

assert(max(abs( ...
    Out.NativeSpectralFractions{1}-Nominal)) > 1e-3);

NumChecks = NumChecks+1;

fprintf('Common spectral support: [%.12g, %.12g]\n', ...
    Out.SpectralFractions(1), ...
    Out.SpectralFractions(end));

fprintf('No extrapolation required.\n');

Report = RecordPass(Report,5,NumChecks,MaxError);



%% 8. Test 6: Independent reference verification

NumChecks = 0;

MaxError = 0;

ReferenceK = Out.NativeKValues{10};

ReferenceY = Out.NativeCurves{10};

T = Out.ReferenceVerification;

ExpectedSharedCounts = zeros(7,1);

for l = 1:7

    c = ExpectedReferenceCandidates(l);

    K = Out.NativeKValues{c};

    Y = Out.NativeCurves{c};

    Difference = zeros(0,2,2);

    for k = 1:numel(K)

        Position = find(ReferenceK == K(k));

        if ~isempty(Position)

            Difference(end+1,:,:) = abs( ...
                Y(k,:,:)-ReferenceY(Position,:,:));
        end
    end

    ExpectedSharedCounts(l) = size(Difference,1);

    assert(T.Layer(l) == l);

    assert(T.CandidateIndex(l) == c);

    assert(T.NumSharedPositions(l) == ...
        ExpectedSharedCounts(l));

    assert(T.IdenticalNativeGrid(l) == ...
        isequal(K,ReferenceK));

    assert(T.Agreement(l));

    NumChecks = NumChecks+5;

    [n,e] = CompareNumeric( ...
        T.MaxAbsoluteDifference(l), ...
        max(Difference(:)),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        T.MeanAbsoluteDifference(l), ...
        mean(Difference(:)),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        Out.ReferenceMaxDifferenceBySessionDirection( ...
            l,:,:),max(Difference,[],1),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

assert(ExpectedSharedCounts(1) < 40);

assert(ExpectedSharedCounts(1) >= 2);

assert(all(ExpectedSharedCounts(2:7) == 107));

assert(~T.IdenticalNativeGrid(1));

assert(all(T.IdenticalNativeGrid(2:7)));

assert(all(T.MaxAbsoluteDifference == 0));

NumChecks = NumChecks+6;

fprintf('Shared native reference positions: %s\n', ...
    mat2str(ExpectedSharedCounts'));

fprintf('Maximum reference discrepancy: %.12g\n', ...
    max(T.MaxAbsoluteDifference));

Report = RecordPass(Report,6,NumChecks,MaxError);



%% 9. Test 7: Independent piecewise-linear interpolation

NumChecks = 0;

MaxError = 0;

Expected = IndependentConsolidation( ...
    Out.NativeSpectralFractions, ...
    Out.NativeCurves, ...
    ExpectedRetained,ExpectedGrid);

[n,e] = CompareNumeric(Out.Curves,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

D = Out.InterpolationDiagnostics;

assert(isequal(D.ConfigurationIndex,(1:55)'));

assert(isequal(D.CandidateIndex,ExpectedRetained));

NumChecks = NumChecks+2;

for p = 1:55

    c = ExpectedRetained(p);

    X = Out.NativeSpectralFractions{c};

    Y = Out.NativeCurves{c};

    NumCoincident = 0;

    CoincidentError = zeros(0,1);

    for k = 1:NumPositions

        Position = find(X == ExpectedGrid(k));

        if ~isempty(Position)

            NumCoincident = NumCoincident+1;

            Difference = abs( ...
                reshape(Out.Curves(k,p,:,:),1,2,2)- ...
                Y(Position,:,:));

            CoincidentError = [ ...
                CoincidentError;Difference(:)];
        end
    end

    assert(D.NumCoincidentPositions(p) == ...
        NumCoincident);

    assert(D.MaxNativeReconstructionError(p) <= Tol);

    NumChecks = NumChecks+2;

    if NumCoincident > 0

        assert(abs(D.MaxCoincidentError(p)- ...
            max(CoincidentError)) <= Tol);

    else

        assert(isnan(D.MaxCoincidentError(p)));
    end

    NumChecks = NumChecks+1;

    % Piecewise-linear interpolation cannot exceed
    % the native curve's global minimum or maximum.

    for session = 1:2

        for direction = 1:2

            Native = Y(:,session,direction);

            Harmonized = Out.Curves( ...
                :,p,session,direction);

            assert(all(Harmonized >= min(Native)-Tol));

            assert(all(Harmonized <= max(Native)+Tol));

            NumChecks = NumChecks+2*numel(Harmonized);
        end
    end
end

fprintf('Independent interpolation comparisons: %d\n', ...
    numel(Expected));

Report = RecordPass(Report,7,NumChecks,MaxError);



%% 10. Test 8: Analytic interpolation and axis identification

NumChecks = 0;

MaxError = 0;

LinearStats = BuildLayerStats(S,M,'linear');

LinearOut = Paper3_ConsolidatePredictionCurves( ...
    LinearStats,NumPositions,ReferenceTolerance);

Expected = zeros(NumPositions,55,2,2);

for p = 1:55

    c = ExpectedRetained(p);

    if ismember(c,ExpectedReferenceCandidates)

        Identity = 10;

    else

        Identity = c;
    end

    for session = 1:2

        for direction = 1:2

            % Independent analytic reconstruction.
            % Distinct coefficients identify the
            % configuration, session and direction.

            Intercept = 0.001*Identity+ ...
                0.015*session-0.02*direction;

            Slope = 0.03+0.002*Identity+ ...
                0.01*session+0.005*direction;

            Expected(:,p,session,direction) = ...
                Intercept+Slope*ExpectedGrid;
        end
    end
end

[n,e] = CompareNumeric(LinearOut.Curves,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

% Distinct session and direction profiles must remain
% distinct after consolidation.

assert(any(abs( ...
    LinearOut.Curves(:,:,1,:)- ...
    LinearOut.Curves(:,:,2,:)) > Tol,'all'));

assert(any(abs( ...
    LinearOut.Curves(:,:,:,1)- ...
    LinearOut.Curves(:,:,:,2)) > Tol,'all'));

NumChecks = NumChecks+2;

fprintf('Analytic linear interpolation verified.\n');

fprintf('Configuration, session and direction axes verified.\n');

Report = RecordPass(Report,8,NumChecks,MaxError);



%% 11. Test 9: Methodological versus numerical deduplication

NumChecks = 0;

MaxError = 0;

Modified = LayerStats;

% Make diffusion alpha=0 numerically identical to
% the normalized Laplacian reference.

Modified{5}.MeanCurves(:,:,:,:,5) = ...
    Modified{5}.MeanCurves(:,:,:,:,1);

% Make two distinct structural properties identical.

Modified{2}.MeanCurves(:,:,:,:,3) = ...
    Modified{2}.MeanCurves(:,:,:,:,1);

% Make the shuffled harmonic configuration identical
% to the individualized reference.

Modified{3}.MeanCurves(:,:,:,:,4) = ...
    Modified{3}.MeanCurves(:,:,:,:,1);

Updated = Paper3_ConsolidatePredictionCurves(Modified);

assert(Updated.NumConfigurations == 55);

assert(isequal(Updated.RetainedIndices, ...
    Out.RetainedIndices));

assert(isequaln(Updated.ConfigurationMetadata, ...
    Out.ConfigurationMetadata));

NumChecks = NumChecks+3;

T = Updated.ConfigurationMetadata;

DiffusionIndex = find(T.Layer == 5 & ...
    T.SourceIndex == 5);

ShuffledIndex = find(T.Layer == 3 & ...
    T.SourceIndex == 4);

PropertyA = find(T.Layer == 2 & T.SourceIndex == 1);

PropertyB = find(T.Layer == 2 & T.SourceIndex == 3);

assert(isscalar(DiffusionIndex));

assert(isscalar(ShuffledIndex));

assert(isscalar(PropertyA));

assert(isscalar(PropertyB));

NumChecks = NumChecks+4;

Pairs = [ ...
    Updated.ReferenceIndex,DiffusionIndex; ...
    Updated.ReferenceIndex,ShuffledIndex; ...
    PropertyA,PropertyB];

for p = 1:size(Pairs,1)

    A = Pairs(p,1);

    B = Pairs(p,2);

    assert(A ~= B);

    assert(T.ConfigurationID(A) ~= ...
        T.ConfigurationID(B));

    [n,e] = CompareNumeric( ...
        Updated.Curves(:,A,:,:), ...
        Updated.Curves(:,B,:,:),0);

    NumChecks = NumChecks+n+2;

    MaxError = max(MaxError,e);
end

fprintf('Distinct identical-curve pairs retained: %d\n', ...
    size(Pairs,1));

Report = RecordPass(Report,9,NumChecks,MaxError);



%% 12. Test 10: Joint-feature exclusion and missingness

NumChecks = 0;

MaxError = 0;

T = Out.AllConfigurationMetadata;

assert(isequal(find(T.DirectionType == "joint"), ...
    ExpectedJointFeatures));

assert(all(~T.IsRetained(ExpectedJointFeatures)));

assert(all(T.ExclusionReason(ExpectedJointFeatures) == ...
    "JointFeature"));

NumChecks = NumChecks+3;

for c = ExpectedJointFeatures'

    Y = Out.NativeCurves{c};

    assert(isequal(size(Y),[107,2,2]));

    assert(all(isfinite(Y(1:106,:,1)),'all'));

    assert(all(isnan(Y(107,:,1)),'all'));

    assert(all(isnan(Y(:,:,2)),'all'));

    assert(nnz(isfinite(Y)) == 212);

    assert(nnz(isnan(Y)) == 216);

    NumChecks = NumChecks+6;
end

% Alter every defined joint-feature prediction.
% The harmonized direction-specific curves must
% remain exactly unchanged.

Modified = LayerStats;

Modified{7}.MeanCurves(1:106,:,:,1,8:13) = ...
    Modified{7}.MeanCurves(1:106,:,:,1,8:13)+10;

Updated = Paper3_ConsolidatePredictionCurves(Modified);

assert(isequaln(Updated.Curves,Out.Curves));

assert(isequaln(Updated.ConfigurationMetadata, ...
    Out.ConfigurationMetadata));

assert(isequaln(Updated.ReferenceVerification, ...
    Out.ReferenceVerification));

NumChecks = NumChecks+3;

for c = ExpectedJointFeatures'

    A = Out.NativeCurves{c};

    B = Updated.NativeCurves{c};

    Valid = isfinite(A);

    assert(isequal(isnan(A),isnan(B)));

    [n,e] = CompareNumeric( ...
        B(Valid)-A(Valid), ...
        10*ones(nnz(Valid),1),Tol);

    NumChecks = NumChecks+n+1;

    MaxError = max(MaxError,e);
end

fprintf('Joint-feature changes do not affect MDS inputs.\n');

Report = RecordPass(Report,10,NumChecks,MaxError);



%% 13. Test 11: Spectral grid resolution sensitivity

NumChecks = 0;

MaxError = 0;

GridSizes = [2,40,100,200];

for q = 1:numel(GridSizes)

    N = GridSizes(q);

    Updated = Paper3_ConsolidatePredictionCurves( ...
        LayerStats,N);

    Grid = linspace( ...
        ExpectedBounds(1),ExpectedBounds(2),N)';

    assert(isequal(size(Updated.Curves),[N,55,2,2]));

    assert(Updated.NumSpectralPositions == N);

    assert(Updated.Metadata.NumSpectralPositions == N);

    assert(isequaln(Updated.ConfigurationMetadata, ...
        Out.ConfigurationMetadata));

    assert(isequaln(Updated.NativeCurves, ...
        Out.NativeCurves));

    assert(isequaln(Updated.ReferenceVerification, ...
        Out.ReferenceVerification));

    NumChecks = NumChecks+6;

    [n,e] = CompareNumeric( ...
        Updated.SpectralFractions,Grid,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    Expected = IndependentConsolidation( ...
        Out.NativeSpectralFractions, ...
        Out.NativeCurves,ExpectedRetained,Grid);

    [n,e] = CompareNumeric( ...
        Updated.Curves,Expected,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        Updated.Curves(1,:,:,:), ...
        Out.Curves(1,:,:,:),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        Updated.Curves(end,:,:,:), ...
        Out.Curves(end,:,:,:),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    fprintf('Common grid with %d positions verified.\n',N);
end

Report = RecordPass(Report,11,NumChecks,MaxError);



%% 14. Test 12: Behavioral factor ordering invariance

NumChecks = 0;

MaxError = 0;

NumPermutations = 0;

for trial = 1:10

    Modified = LayerStats;

    for l = 1:7

        Order = randperm(Stream,4);

        Modified{l} = PermuteFactors( ...
            Modified{l},l,Order);

        NumPermutations = NumPermutations+1;
    end

    Updated = Paper3_ConsolidatePredictionCurves(Modified);

    assert(isequaln(Updated,Out));

    NumChecks = NumChecks+1;
end

% Check column-oriented layer cell arrays.

Updated = Paper3_ConsolidatePredictionCurves(LayerStats');

assert(isequaln(Updated,Out));

NumChecks = NumChecks+1;

% Check row and column metadata conventions.

Modified = LayerStats;

for l = 1:7

    Modified{l}.FactorNames = ...
        Modified{l}.FactorNames';

    Modified{l}.SubjectIndices = ...
        Modified{l}.SubjectIndices';

    Modified{l}.SessionNames = ...
        Modified{l}.SessionNames';

    Modified{l}.DirectionNames = ...
        Modified{l}.DirectionNames';

    if l == 1

        for p = 1:8

            Entry = Modified{l}.Curves{p};

            Entry.realizedFraction = ...
                Entry.realizedFraction';

            Entry.KValues = Entry.KValues';

            Modified{l}.Curves{p} = Entry;
        end

    else

        Modified{l}.SpectralFractions = ...
            Modified{l}.SpectralFractions';

        Modified{l}.KValues = Modified{l}.KValues';
    end
end

Updated = Paper3_ConsolidatePredictionCurves(Modified);

assert(isequaln(Updated,Out));

NumChecks = NumChecks+1;

fprintf('Independent layer factor permutations: %d\n', ...
    NumPermutations);

fprintf('Factor ordering invariance: exact.\n');

Report = RecordPass(Report,12,NumChecks,MaxError);



%% 15. Test 13: Native and double prediction precision

NumChecks = 0;

MaxError = 0;

SingleStats = ConvertPrecision(LayerStats,'single');

ConvertedStats = ConvertPrecision(SingleStats,'double');

SingleOut = Paper3_ConsolidatePredictionCurves(SingleStats);

ConvertedOut = ...
    Paper3_ConsolidatePredictionCurves(ConvertedStats);

assert(all(SingleOut.AllConfigurationMetadata. ...
    NativePrecision == "single"));

assert(all(ConvertedOut.AllConfigurationMetadata. ...
    NativePrecision == "double"));

assert(isa(SingleOut.Curves,'double'));

NumChecks = NumChecks+3;

[n,e] = CompareNumeric( ...
    SingleOut.Curves,ConvertedOut.Curves,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

for c = 1:67

    [n,e] = CompareNumeric( ...
        SingleOut.NativeCurves{c}, ...
        ConvertedOut.NativeCurves{c},0);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

% Native precision is provenance metadata.
% Remove only this expected distinction before
% comparing the complete output structures.

A = SingleOut;

B = ConvertedOut;

A.AllConfigurationMetadata.NativePrecision = [];

B.AllConfigurationMetadata.NativePrecision = [];

A.ConfigurationMetadata.NativePrecision = [];

B.ConfigurationMetadata.NativePrecision = [];

assert(isequaln(A,B));

NumChecks = NumChecks+1;

% Verify mixed-precision inputs, corresponding to
% the actual layer-specific precision conventions.

MixedStats = LayerStats;

MixedStats{7}.MeanCurves = ...
    single(MixedStats{7}.MeanCurves);

MixedOut = Paper3_ConsolidatePredictionCurves(MixedStats);

ExplicitDouble = MixedStats;

ExplicitDouble{7}.MeanCurves = ...
    double(ExplicitDouble{7}.MeanCurves);

DoubleOut = ...
    Paper3_ConsolidatePredictionCurves(ExplicitDouble);

[n,e] = CompareNumeric( ...
    MixedOut.Curves,DoubleOut.Curves,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

assert(all(MixedOut.AllConfigurationMetadata. ...
    NativePrecision(55:67) == "single"));

assert(all(MixedOut.AllConfigurationMetadata. ...
    NativePrecision(1:54) == "double"));

NumChecks = NumChecks+2;

% Interpolation is a convex combination of neighboring
% values. Input quantization therefore bounds the
% corresponding interpolation discrepancy, apart
% from negligible double-precision arithmetic error.

QuantizationBound = 0;

for c = ExpectedRetained'

    Difference = abs( ...
        SingleOut.NativeCurves{c}-Out.NativeCurves{c});

    QuantizationBound = max( ...
        QuantizationBound,max(Difference(:)));
end

CurveDifference = max(abs( ...
    SingleOut.Curves(:)-Out.Curves(:)));

assert(CurveDifference <= QuantizationBound+Tol);

NumChecks = NumChecks+1;

fprintf('Maximum input quantization: %.12g\n', ...
    QuantizationBound);

fprintf('Maximum harmonized curve discrepancy: %.12g\n', ...
    CurveDifference);

fprintf('Single input versus explicit double: exact.\n');

Report = RecordPass(Report,13,NumChecks,MaxError);



%% 16. Test 14: Reference tolerance and discrepancy detection

NumChecks = 0;

MaxError = 0;


%% 16.1. Small reference discrepancies

Modified = LayerStats;

Delta = ReferenceTolerance/4;

% Perturb the Layer 7 FC reference only.

Modified{7}.MeanCurves(20,2,1,2,1) = ...
    Modified{7}.MeanCurves(20,2,1,2,1)+Delta;

Updated = Paper3_ConsolidatePredictionCurves( ...
    Modified,NumPositions,ReferenceTolerance);

assert(Updated.Metadata.ReferenceAgreementVerified);

assert(Updated.ReferenceVerification.Agreement(7));

assert(isequaln(Updated.Curves,Out.Curves));

NumChecks = NumChecks+3;

[n,e] = CompareNumeric( ...
    Updated.ReferenceVerification. ...
    MaxAbsoluteDifference(7),Delta,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

Expected = zeros(1,2,2);

Expected(1,1,2) = Delta;

[n,e] = CompareNumeric( ...
    Updated.ReferenceMaxDifferenceBySessionDirection( ...
        7,:,:),Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

[n,e] = CompareNumeric( ...
    Updated.ReferenceVerification. ...
    MeanAbsoluteDifference(7),Delta/(107*4),Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 16.2. Discrepancy above the reference tolerance

Modified = LayerStats;

Modified{7}.MeanCurves(20,2,1,2,1) = ...
    Modified{7}.MeanCurves(20,2,1,2,1)+ ...
    2*ReferenceTolerance;

ExpectFailure(Modified,NumPositions,ReferenceTolerance);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;


%% 16.3. Layer 1 reference at shared native positions

Modified = LayerStats;

K1 = Modified{1}.Curves{3,1}.KValues(:);

K2 = Modified{2}.KValues(:);

Shared = find(ismember(K1,K2));

Unshared = find(~ismember(K1,K2));

assert(~isempty(Shared));

assert(~isempty(Unshared));

NumChecks = NumChecks+2;

Position = Shared(1);

Modified{1}.Curves{3,1}.meanR2( ...
    Position,2,2,1) = ...
    Modified{1}.Curves{3,1}.meanR2( ...
    Position,2,2,1)+2*ReferenceTolerance;

ExpectFailure(Modified,NumPositions,ReferenceTolerance);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;


%% 16.4. Unshared native positions are not compared

Modified = LayerStats;

Position = Unshared(1);

Modified{1}.Curves{3,1}.meanR2( ...
    Position,2,2,1) = ...
    Modified{1}.Curves{3,1}.meanR2( ...
    Position,2,2,1)+0.01;

Updated = Paper3_ConsolidatePredictionCurves(Modified);

assert(Updated.ReferenceVerification.Agreement(1));

assert(Updated.ReferenceVerification. ...
    MaxAbsoluteDifference(1) == 0);

assert(isequaln(Updated.Curves,Out.Curves));

assert(~isequaln(Updated.NativeCurves{3}, ...
    Out.NativeCurves{3}));

NumChecks = NumChecks+4;


%% 16.5. Configurable reference tolerance

Modified = LayerStats;

Modified{3}.MeanCurves(30,2,1,1,1) = ...
    Modified{3}.MeanCurves(30,2,1,1,1)+1e-5;

ExpectFailure(Modified,NumPositions,1e-6);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

Updated = Paper3_ConsolidatePredictionCurves( ...
    Modified,NumPositions,2e-5);

assert(Updated.Metadata.ReferenceTolerance == 2e-5);

assert(Updated.ReferenceVerification.Agreement(3));

NumChecks = NumChecks+3;

[n,e] = CompareNumeric( ...
    Updated.ReferenceVerification. ...
    MaxAbsoluteDifference(3),1e-5,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 16.6. Exact reference agreement with zero tolerance

Updated = Paper3_ConsolidatePredictionCurves( ...
    LayerStats,NumPositions,0);

assert(Updated.Metadata.ReferenceAgreementVerified);

assert(all(Updated.ReferenceVerification. ...
    MaxAbsoluteDifference == 0));

NumChecks = NumChecks+2;

fprintf('Reference discrepancy detection verified.\n');

fprintf('Shared and unshared native cutoffs distinguished.\n');

Report = RecordPass(Report,14,NumChecks,MaxError);



%% 17. Test 15: Invalid inputs and statistical metadata

NumChecks = 0;

MaxError = 0;


%% 17.1. Invalid function arguments

Cases = { ...
    []; ...
    1; ...
    struct(); ...
    LayerStats(1:6); ...
    [LayerStats,LayerStats(1)]; ...
    reshape([LayerStats,LayerStats(1)],2,4)};

for q = 1:numel(Cases)

    ExpectFailure(Cases{q});

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end

InvalidGridSizes = { ...
    0,1,-1,2.5,NaN,Inf,[40,100],1+1i,'100'};

for q = 1:numel(InvalidGridSizes)

    ExpectFailure(LayerStats,InvalidGridSizes{q});

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end

InvalidTolerances = { ...
    -1,NaN,Inf,[1e-6,1e-5],1+1i,'1e-6'};

for q = 1:numel(InvalidTolerances)

    ExpectFailure( ...
        LayerStats,NumPositions,InvalidTolerances{q});

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end


%% 17.2. Invalid layer structures and metadata

RequiredFields = { ...
    'Metadata','FactorNames','SessionNames', ...
    'DirectionNames','SubjectIndices', ...
    'Resampling','NumRegions'};

for q = 1:numel(RequiredFields)

    Modified = LayerStats;

    Modified{2} = rmfield( ...
        Modified{2},RequiredFields{q});

    ExpectFailure(Modified);

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end

Cases = { ...
    SetLayerField(LayerStats,2, ...
        {'Metadata','Layer'},3); ...
    SetLayerField(LayerStats,2, ...
        {'Metadata','FormatVersion'},2); ...
    SetLayerField(LayerStats,2, ...
        {'FactorNames'}, ...
        {'MentalHealth','Unknown', ...
         'ProcessingSpeed','SubstanceUse'}); ...
    SetLayerField(LayerStats,2, ...
        {'FactorNames'}, ...
        {'MentalHealth','Cognition', ...
         'Cognition','SubstanceUse'}); ...
    SetLayerField(LayerStats,2, ...
        {'FactorNames'}, ...
        {'MentalHealth','Cognition','ProcessingSpeed'}); ...
    SetLayerField(LayerStats,2, ...
        {'FactorNames'}, ...
        {'MentalHealth','Cognition', ...
         'ProcessingSpeed','Unknown'}); ...
    SetLayerField(LayerStats,2, ...
        {'SessionNames'},{'REST2','REST1'}); ...
    SetLayerField(LayerStats,2, ...
        {'DirectionNames'},{'high','low'}); ...
    SetLayerField(LayerStats,2, ...
        {'SubjectIndices'},ones(S,1)); ...
    SetLayerField(LayerStats,2, ...
        {'SubjectIndices'},zeros(S,1)); ...
    SetLayerField(LayerStats,2, ...
        {'SubjectIndices'},(1:S)'); ...
    SetLayerField(LayerStats,2, ...
        {'SubjectIndices'}, ...
        flipud(LayerStats{2}.SubjectIndices)); ...
    SetLayerField(LayerStats,2, ...
        {'Resampling','NumSplits'},M+1); ...
    SetLayerField(LayerStats,2, ...
        {'Resampling','NumTrain'},49*ones(M,1)); ...
    SetLayerField(LayerStats,2, ...
        {'Resampling','NumTest'},11*ones(M,1)); ...
    SetLayerField(LayerStats,2, ...
        {'NumRegions'},274); ...
    SetLayerField(LayerStats,1, ...
        {'NumRegions'},ExpectedRegions+1)};

for q = 1:numel(Cases)

    ExpectFailure(Cases{q});

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end


%% 17.3. Invalid configuration identities

Cases = { ...
    SetLayerField(LayerStats,2, ...
        {'BaselineIndex'},1); ...
    SetLayerField(LayerStats,3, ...
        {'BaselineIndex'},2); ...
    SetLayerField(LayerStats,4, ...
        {'ReferenceIndex'},2); ...
    SetLayerField(LayerStats,5, ...
        {'ReferenceIndex'},2); ...
    SetLayerField(LayerStats,6, ...
        {'ReferenceIndex'},2); ...
    SetLayerField(LayerStats,7, ...
        {'ReferenceIndex'},2); ...
    SetLayerField(LayerStats,2, ...
        {'ConfigurationNames'}, ...
        {'A','B','C','D','E'}); ...
    SetLayerField(LayerStats,2, ...
        {'ConfigurationNames'}, ...
        {'FiberCount','NormalizedFiberDensity', ...
         'FiberCount','MedianFA','MedianADC'}); ...
    SetLayerField(LayerStats,2, ...
        {'ConfigurationNames'}, ...
        {'FiberCount','NormalizedFiberDensity', ...
         '','MedianFA','MedianADC'}); ...
    SetLayerField(LayerStats,3, ...
        {'ConfigurationNames'},{'A','B','C','D'}); ...
    SetLayerField(LayerStats,7, ...
        {'FeatureIsJoint'},false(13,1)); ...
    SetLayerField(LayerStats,7, ...
        {'FeatureIsJoint'},ones(13,1)); ...
    SetLayerField(LayerStats,7, ...
        {'FeatureIsJoint'},false(12,1))};

for q = 1:numel(Cases)

    ExpectFailure(Cases{q});

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end


%% 17.4. Invalid spectral coordinates

K = LayerStats{2}.KValues;

X = LayerStats{2}.SpectralFractions;

Cases = { ...
    SetLayerField(LayerStats,2, ...
        {'KValues'},flipud(K)); ...
    SetLayerField(LayerStats,2, ...
        {'KValues'},K+0.5); ...
    SetLayerField(LayerStats,2, ...
        {'KValues'},[0;K(2:end)]); ...
    SetLayerField(LayerStats,2, ...
        {'KValues'},[K(1:end-1);217]); ...
    SetLayerField(LayerStats,2, ...
        {'KValues'},[K(1:end-1);K(end-1)]); ...
    SetLayerField(LayerStats,2, ...
        {'SpectralFractions'},X+1e-3); ...
    SetLayerField(LayerStats,2, ...
        {'SpectralFractions'},flipud(X)); ...
    SetLayerField(LayerStats,2, ...
        {'SpectralFractions'},[NaN;X(2:end)]); ...
    SetLayerField(LayerStats,2, ...
        {'SpectralFractions'},X(1:end-1)); ...
    SetLayerField(LayerStats,2, ...
        {'KValues'},K(1:end-1))};

for q = 1:numel(Cases)

    ExpectFailure(Cases{q});

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end

% Valid coordinates but a different dense reference
% grid must also be rejected.

Modified = LayerStats;

Modified{3}.KValues(1) = 4;

Modified{3}.SpectralFractions = ...
    Modified{3}.KValues/216;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;


%% 17.5. Invalid prediction curves

InvalidValues = {NaN,Inf,-Inf,0.1+1i};

for q = 1:numel(InvalidValues)

    Modified = LayerStats;

    Modified{2}.MeanCurves(1,2,1,1,1) = ...
        InvalidValues{q};

    ExpectFailure(Modified);

    NumInvalidRejected = NumInvalidRejected+1;

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumChecks = NumChecks+1;
end

Modified = LayerStats;

Modified{2}.MeanCurves = ...
    uint8(Modified{2}.MeanCurves);

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{2}.MeanCurves = ...
    Modified{2}.MeanCurves(1:end-1,:,:,:,:);

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{2}.MeanCurves = ...
    Modified{2}.MeanCurves(:,:,:,:,1:4);

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;


%% 17.6. Invalid structural missingness

Modified = LayerStats;

Modified{7}.MeanCurves(1,2,1,1,8) = NaN;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{7}.MeanCurves(end,2,1,1,8) = 0;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{7}.MeanCurves(1,2,1,2,8) = 0;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;


%% 17.7. Invalid Layer 1 metadata

Modified = LayerStats;

Modified{1}.Curves{1,1}.numRegions = 69;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{1}.Curves{1,1}.realizedFraction = ...
    Modified{1}.Curves{1,1}.fraction;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{1}.Curves{1,1}.meanR2(1,2,1,1) = NaN;

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

Modified = LayerStats;

Modified{1}.Curves = Modified{1}.Curves(:);

ExpectFailure(Modified);

NumInvalidRejected = NumInvalidRejected+1;

NumInvalidAttempted = NumInvalidAttempted+1;

NumChecks = NumChecks+1;

assert(NumInvalidRejected == NumInvalidAttempted);

NumChecks = NumChecks+1;

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalidRejected,NumInvalidAttempted);

Report = RecordPass(Report,15,NumChecks,MaxError);



%% 18. Test 16: Optional empirical verification

if ~isempty(ValidationOpts.EmpiricalLayerStats)

    NumChecks = 0;

    MaxError = 0;

    EmpiricalStats = ValidationOpts.EmpiricalLayerStats;

    Empirical = Paper3_ConsolidatePredictionCurves( ...
        EmpiricalStats,NumPositions,ReferenceTolerance);

    assert(Empirical.NumConfigurations == 55);

    assert(Empirical.Metadata.NumSubjects == 875);

    assert(isequal(Empirical.RetainedIndices, ...
        ExpectedRetained));

    assert(isequal(Empirical.ExcludedIndices, ...
        ExpectedExcluded));

    assert(isequal(Empirical.ReferenceCandidates, ...
        ExpectedReferenceCandidates));

    assert(Empirical.Metadata.ReferenceAgreementVerified);

    assert(all(isfinite(Empirical.Curves(:))));

    NumChecks = NumChecks+7;

    [n,e] = CompareNumeric( ...
        Empirical.SpectralFractions,ExpectedGrid,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    Expected = IndependentConsolidation( ...
        Empirical.NativeSpectralFractions, ...
        Empirical.NativeCurves, ...
        ExpectedRetained,ExpectedGrid);

    [n,e] = CompareNumeric( ...
        Empirical.Curves,Expected,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    fprintf('Empirical reference verification:\n\n');

    disp(Empirical.ReferenceVerification);

    fprintf('Maximum empirical reference discrepancy: ');

    fprintf('%.12g\n',max(Empirical. ...
        ReferenceVerification.MaxAbsoluteDifference));


    % Verify interpolation at alternative resolutions.
    % MDS sensitivity itself is assessed separately.

    for N = [40,200]

        Updated = Paper3_ConsolidatePredictionCurves( ...
            EmpiricalStats,N,ReferenceTolerance);

        Grid = linspace( ...
            ExpectedBounds(1),ExpectedBounds(2),N)';

        Expected = IndependentConsolidation( ...
            Empirical.NativeSpectralFractions, ...
            Empirical.NativeCurves, ...
            ExpectedRetained,Grid);

        [n,e] = CompareNumeric( ...
            Updated.Curves,Expected,Tol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        assert(isequaln(Updated.ConfigurationMetadata, ...
            Empirical.ConfigurationMetadata));

        NumChecks = NumChecks+1;
    end

    NumEmpiricalVerified = 7;

    Report = RecordPass(Report,16,NumChecks,MaxError);

else

    fprintf('Optional empirical verification skipped.\n\n');
end



%% 19. Final validation summary

TotalExecutionTime = toc(ValidationTimer);

fprintf('\n=============================================\n');

fprintf('Cross-layer consolidation validation summary\n');

fprintf('=============================================\n\n');

disp(Report);

fprintf('Mandatory tests passed: %d/%d\n', ...
    nnz(Report.Passed(1:NumMandatory)),NumMandatory);

fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Report.Passed & Report.Executed), ...
    nnz(Report.Executed));

fprintf('Skipped tests: %d\n',nnz(~Report.Executed));

fprintf('Total recorded checks: %d\n', ...
    sum(Report.NumChecks));

fprintf('Maximum numerical error: %.12g\n', ...
    max(Report.MaxError));

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalidRejected,NumInvalidAttempted);

fprintf('Empirical layer outputs verified: %d\n', ...
    NumEmpiricalVerified);

fprintf('Initial analysis time: %.4f seconds\n', ...
    InitialAnalysisTime);

fprintf('Total execution time: %.4f seconds\n', ...
    TotalExecutionTime);

assert(all(Report.Passed(1:NumMandatory)));

assert(all(Report.Passed(Report.Executed)));

fprintf('\nAll executed cross-layer consolidation ');

fprintf('validation tests passed.\n');



%% Local functions

function LayerStats = BuildLayerStats(S,M,CurveType)
% Generate synthetic layer-specific statistical outputs.
%
% Only fields consumed by the consolidation function
% are generated. Behavioral inference is not rerun.



    %% 1. Shared metadata

    Counts = [8,5,4,25,7,5,13];

    Regions = [ ...
         68,126; ...
        114,172; ...
        216,274; ...
        446,504];

    ReferenceCandidates = [3;10;14;18;43;50;55];

    DenseK = [5:2:215,216]';

    DenseX = DenseK/216;

    Nominal = (0.025:0.025:1)';

    FactorNames = { ...
        'MentalHealth','Cognition', ...
        'ProcessingSpeed','SubstanceUse'};

    SubjectIndices = (100001:100000+S)';

    NumTest = 11+mod((1:M)',2);

    NumTrain = S-NumTest;

    Resampling = struct();

    Resampling.NumSplits = M;

    Resampling.NumTrain = NumTrain;

    Resampling.NumTest = NumTest;

    Resampling.TestTrainRatios = NumTest./NumTrain;

    Resampling.MeanTestTrainRatio = ...
        mean(Resampling.TestTrainRatios);

    Resampling.Correction = ...
        1/M+Resampling.MeanTestTrainRatio;

    LayerStats = cell(1,7);

    c = 0;



    %% 2. Generate each layer

    for l = 1:7

        Stats = struct();

        Stats.Metadata.FormatVersion = 1;

        Stats.Metadata.Layer = l;

        Stats.FactorNames = FactorNames;

        Stats.SessionNames = {'REST1','REST2'};

        Stats.DirectionNames = {'low','high'};

        Stats.SubjectIndices = SubjectIndices;

        Stats.Resampling = Resampling;

        C = Counts(l);

        Names = ExpectedNames(l);


        %% 2.1. Layer 1: Atlas configurations

        if l == 1

            Stats.NumRegions = Regions;

            Stats.ConfigurationNames = reshape(Names,4,2);

            Stats.Curves = cell(4,2);

            for p = 1:C

                c = c+1;

                [sc,v] = ind2sub([4,2],p);

                R = Regions(sc,v);

                K = max(round(Nominal*R),1);

                X = K/R;

                Identity = c;

                if ismember(c,ReferenceCandidates)

                    Identity = 10;
                end

                Entry = struct();

                Entry.numRegions = R;

                Entry.KValues = K;

                Entry.fraction = Nominal;

                Entry.realizedFraction = X;

                Entry.meanR2 = BuildCurves( ...
                    X,Identity,CurveType);

                Stats.Curves{sc,v} = Entry;
            end

            LayerStats{l} = Stats;

            continue;
        end


        %% 2.2. Layers 2-7: Dense spectral sampling

        Stats.NumRegions = 216;

        Stats.KValues = DenseK;

        Stats.SpectralFractions = DenseX;

        Stats.MeanCurves = ...
            nan(numel(DenseK),4,2,2,C);

        if l == 7

            Stats.FeatureLabels = Names;

            Stats.FeatureIsJoint = ...
                [false(1,7),true(1,6)];

            Stats.ReferenceIndex = 1;

        else

            Stats.ConfigurationNames = Names;

            switch l

                case 2

                    Stats.BaselineIndex = 2;

                case 3

                    Stats.BaselineIndex = 1;

                otherwise

                    Stats.ReferenceIndex = 1;
            end
        end

        for p = 1:C

            c = c+1;

            Identity = c;

            if ismember(c,ReferenceCandidates)

                Identity = 10;
            end

            Y = BuildCurves(DenseX,Identity,CurveType);

            if l == 7 && p >= 8

                Y(end,:,:,1) = NaN;

                Y(:,:,:,2) = NaN;
            end

            Stats.MeanCurves(:,:,:,:,p) = Y;
        end

        LayerStats{l} = Stats;
    end

    assert(c == 67);
end



function Y = BuildCurves(X,Identity,CurveType)
% Generate deterministic prediction curves with
% distinguishable factor, session and direction axes.

    X = X(:);

    Y = zeros(numel(X),4,2,2);

    for factor = 1:4

        for session = 1:2

            for direction = 1:2

                Intercept = 0.001*Identity+ ...
                    0.015*session-0.02*direction;

                Slope = 0.03+0.002*Identity+ ...
                    0.01*session+0.005*direction;

                Current = Intercept+Slope*X;

                % Cognition is factor 2.
                % Other factors are deliberately distinct.

                Current = Current+0.2*(factor-2);

                switch CurveType

                    case 'linear'

                        % No additional terms.

                    case 'nonlinear'

                        Current = Current+ ...
                            0.025*sin( ...
                            (1+mod(Identity,5))*pi*X)+ ...
                            0.01*session*X.^2- ...
                            0.005*direction*X.^3;

                    otherwise

                        error('Unknown synthetic curve type.');
                end

                Y(:,factor,session,direction) = Current;
            end
        end
    end
end



function Names = ExpectedNames(Layer)
% Return synthetic configuration labels in the
% layer-specific statistical ordering.

    switch Layer

        case 1

            Names = { ...
                'Scale1_Cortex', ...
                'Scale2_Cortex', ...
                'Scale3_Cortex', ...
                'Scale4_Cortex', ...
                'Scale1_WithSC', ...
                'Scale2_WithSC', ...
                'Scale3_WithSC', ...
                'Scale4_WithSC'};

        case 2

            Names = { ...
                'FiberCount', ...
                'NormalizedFiberDensity', ...
                'MedianLength', ...
                'MedianFA', ...
                'MedianADC'};

        case 3

            Names = { ...
                'Individualized', ...
                'AllEdges_AllValues', ...
                'ConsensusEdges_AllValues', ...
                'ShuffledIndividual_Realization01'};

        case 4

            Names = cell(1,25);

            Names{1} = 'Raw';

            Kernels = {'Cosine','Gaussian','Spearman'};

            Methods = {'KNN','MST'};

            Densities = [10,20,30,40];

            c = 1;

            for ker = 1:3

                for method = 1:2

                    for density = 1:4

                        c = c+1;

                        Names{c} = sprintf( ...
                            '%s_%s_%02d', ...
                            Kernels{ker}, ...
                            Methods{method}, ...
                            Densities(density));
                    end
                end
            end

        case 5

            Names = { ...
                'NormalizedLaplacian', ...
                'UnnormalizedLaplacian', ...
                'Adjacency', ...
                'Modularity', ...
                'Diffusion_0', ...
                'Diffusion_05', ...
                'Diffusion_1'};

        case 6

            Names = { ...
                'Rectangular_NFD', ...
                'Heat_Indices', ...
                'Heat_Power', ...
                'Regularized_Indices', ...
                'Regularized_Power'};

        case 7

            Names = { ...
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

        otherwise

            error('Unsupported synthetic layer.');
    end
end



function Expected = IndependentConsolidation( ...
    NativeX,NativeY,RetainedIndices,Grid)
% Independently interpolate each retained native curve
% using explicit neighboring spectral positions.

    N = numel(Grid);

    C = numel(RetainedIndices);

    Expected = nan(N,C,2,2);

    for p = 1:C

        c = RetainedIndices(p);

        X = NativeX{c};

        Y = NativeY{c};

        for session = 1:2

            for direction = 1:2

                Current = Y(:,session,direction);

                Expected(:,p,session,direction) = ...
                    IndependentInterpolation( ...
                    X,Current,Grid);
            end
        end
    end
end



function Yq = IndependentInterpolation(X,Y,Xq)
% Evaluate the piecewise-linear interpolant without
% calling interp1 or another interpolation routine.

    X = double(X(:));

    Y = double(Y(:));

    Xq = double(Xq(:));

    assert(numel(X) == numel(Y));

    assert(all(diff(X) > 0));

    assert(all(Xq >= X(1) & Xq <= X(end)));

    Yq = nan(size(Xq));

    for q = 1:numel(Xq)

        Current = Xq(q);

        Exact = find(X == Current,1);

        if ~isempty(Exact)

            Yq(q) = Y(Exact);

        else

            Left = find(X < Current,1,'last');

            Right = Left+1;

            assert(~isempty(Left));

            assert(Right <= numel(X));

            Weight = (Current-X(Left))/ ...
                (X(Right)-X(Left));

            assert(Weight >= 0 && Weight <= 1);

            Yq(q) = (1-Weight)*Y(Left)+ ...
                Weight*Y(Right);
        end
    end
end



function Stats = PermuteFactors(Stats,Layer,Order)
% Consistently reorder behavioral factors and their
% corresponding prediction curve dimension.

    Stats.FactorNames = Stats.FactorNames(Order);

    if Layer == 1

        for p = 1:numel(Stats.Curves)

            Entry = Stats.Curves{p};

            Entry.meanR2 = Entry.meanR2(:,Order,:,:);

            Stats.Curves{p} = Entry;
        end

    else

        Stats.MeanCurves = ...
            Stats.MeanCurves(:,Order,:,:,:);
    end
end



function LayerStats = ConvertPrecision(LayerStats,Precision)
% Convert prediction curves without altering the
% spectral coordinates or other statistical metadata.

    for l = 1:7

        if l == 1

            for p = 1:numel(LayerStats{l}.Curves)

                Entry = LayerStats{l}.Curves{p};

                Entry.meanR2 = cast( ...
                    Entry.meanR2,Precision);

                LayerStats{l}.Curves{p} = Entry;
            end

        else

            LayerStats{l}.MeanCurves = cast( ...
                LayerStats{l}.MeanCurves,Precision);
        end
    end
end



function LayerStats = SetLayerField( ...
    LayerStats,Layer,Path,Value)
% Replace a field within one synthetic layer output.

    LayerStats{Layer} = SetField( ...
        LayerStats{Layer},Path,Value);
end



function S = SetField(S,Path,Value)
% Recursively replace a nested structure field.

    if numel(Path) == 1

        S.(Path{1}) = Value;

    else

        S.(Path{1}) = SetField( ...
            S.(Path{1}),Path(2:end),Value);
    end
end



function [NumChecks,MaxError] = CompareNumeric(A,B,Tol)
% Compare dimensions, missingness and finite numerical
% agreement.

    assert(isequal(size(A),size(B)), ...
        'Numerical comparison dimension mismatch.');

    A = double(A);

    B = double(B);

    assert(isequal(isnan(A),isnan(B)), ...
        'Numerical comparison NaN pattern mismatch.');

    assert(isequal(isinf(A),isinf(B)), ...
        'Numerical comparison Inf pattern mismatch.');

    Infinite = isinf(A);

    assert(isequal(A(Infinite),B(Infinite)));

    Valid = isfinite(A);

    Difference = abs(A(Valid)-B(Valid));

    if isempty(Difference)

        MaxError = 0;

    else

        MaxError = max(Difference);
    end

    assert(all(Difference <= Tol), ...
        'Maximum numerical error %.16g exceeds %.16g.', ...
        MaxError,Tol);

    NumChecks = numel(A);
end



function ExpectFailure(varargin)
% Require rejection of an invalid consolidation input.
%
% No particular MATLAB exception identifier is imposed.

    Rejected = false;

    try

        Paper3_ConsolidatePredictionCurves(varargin{:});

    catch

        Rejected = true;
    end

    assert(Rejected, ...
        'An invalid consolidation input was accepted.');
end



function Report = RecordPass( ...
    Report,Test,NumChecks,MaxError)
% Record and display a successfully completed test.

    Report.Executed(Test) = true;

    Report.Passed(Test) = true;

    Report.NumChecks(Test) = NumChecks;

    Report.MaxError(Test) = MaxError;

    fprintf('Test %02d passed: %s\n', ...
        Test,char(Report.Description(Test)));

    fprintf('  Checks: %d | Maximum error: %.12g\n\n', ...
        NumChecks,MaxError);
end