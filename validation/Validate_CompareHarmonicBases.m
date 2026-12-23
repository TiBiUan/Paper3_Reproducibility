% Validate_CompareHarmonicBases
%
% Description:
%   Validates GSPTB_CompareHarmonicBases against the
%   historical structural comparison implementation
%   and independent mathematical reference quantities.
%
%   Includes synthetic tests and empirical harmonic
%   basis comparisons across structural connectivity
%   properties.
%
% Dependencies:
%   GSPTB_CompareHarmonicBases
%   GSPTB_CompareStructureFunction_Original
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics
%   matchpairs
%
% See also:
%   Validate_Layer2
%   Validate_CrossLayerConsistency



%% 1. Validation initialization

clear;
clc;

ValidationTimer = tic;

rng(42,'twister');

TestsPassed = 0;

NumTests = 13;

Tolerance = 1e-12;

fprintf('\nHarmonic basis comparison validation\n');

fprintf('====================================\n\n');



%% 2. Synthetic harmonic bases

R = 12;

KValues = 1:R;

[U,~] = qr(randn(R));

Opts = struct;

Opts.ConditionNames = {'Alternative'};
Opts.HungarianReferenceOrder = false;



%% 3. Test 1 - Identical harmonic bases

Out = GSPTB_CompareHarmonicBases( ...
    {U},{U},KValues,Opts);

CompareNumeric( ...
    Out.Hungarian,ones(1,1,R),Tolerance);

CompareNumeric( ...
    Out.ProjectorLow,ones(1,R),Tolerance);

CompareNumeric( ...
    Out.ProjectorHigh(:,1:R-1), ...
    ones(1,R-1),Tolerance);

assert(isnan(Out.ProjectorHigh(:,R)));

assert(isnan(Out.ProjectorHighDistance(:,R)));

TestsPassed = TestsPassed+1;

fprintf('Test 1 passed: identical bases.\n');



%% 4. Test 2 - Harmonic sign invariance

Signs = 2*(rand(1,R) > 0.5)-1;

USigned = U.*Signs;

Current = GSPTB_CompareHarmonicBases( ...
    {U},{USigned},KValues,Opts);

CompareNumeric( ...
    Current.Hungarian,Out.Hungarian,Tolerance);

CompareNumeric( ...
    Current.ProjectorLow,Out.ProjectorLow,Tolerance);

CompareNumeric( ...
    Current.ProjectorHigh,Out.ProjectorHigh,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 2 passed: harmonic sign invariance.\n');



%% 5. Test 3 - Permuted harmonic bases

Permutation = R:-1:1;

UPermuted = U(:,Permutation);

Current = GSPTB_CompareHarmonicBases( ...
    {U},{UPermuted},KValues,Opts);

CompareNumeric( ...
    Current.Hungarian,ones(1,1,R),Tolerance);

% Independent projector overlaps for a reversed basis.
ExpectedLow = zeros(1,R);

ExpectedHigh = nan(1,R);

for k = 1:R

    ExpectedLow(k) = max(0,2*k-R)/k;

    if k < R

        ExpectedHigh(k) = ...
            max(0,R-2*k)/(R-k);
    end
end

CompareNumeric( ...
    Current.ProjectorLow,ExpectedLow,Tolerance);

CompareNumeric( ...
    Current.ProjectorHigh,ExpectedHigh,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 3 passed: permuted harmonic bases.\n');



%% 6. Test 4 - Hungarian assignment ordering

% Construct a basis with distinct matched overlaps.
U0 = eye(4);

Theta1 = 0.15;

Theta2 = 0.45;

Q1 = [cos(Theta1),-sin(Theta1); ...
      sin(Theta1), cos(Theta1)];

Q2 = [cos(Theta2),-sin(Theta2); ...
      sin(Theta2), cos(Theta2)];

U1 = blkdiag(Q1,Q2);

U1 = U1(:,[3,1,4,2]);

Current = GSPTB_CompareHarmonicBases( ...
    {U0},{U1},1:4,Opts);

Historical = GSPTB_CompareStructureFunction_Original( ...
    {U0},{U1},1:4,[],[],Opts);

assert(isequaln( ...
    Current.Hungarian,Historical.Hungarian));

ReferenceIndices = reshape( ...
    Current.HungarianReferenceIndex,[],1);

MatchedValues = reshape( ...
    Current.Hungarian,[],1);

assert(isequal(sort(ReferenceIndices),(1:4)'));

% Recover reference-harmonic ordering.
OrderedValues = nan(4,1);

OrderedValues(ReferenceIndices) = MatchedValues;

ExpectedValues = [ ...
    cos(Theta1)^2; ...
    cos(Theta1)^2; ...
    cos(Theta2)^2; ...
    cos(Theta2)^2];

CompareNumeric( ...
    OrderedValues,ExpectedValues,Tolerance);

SyntheticReferenceOrder = isequal( ...
    ReferenceIndices,(1:4)');

fprintf('Synthetic assignment in reference order: %d\n', ...
    SyntheticReferenceOrder);

fprintf('Returned reference indices: ');

fprintf('%d ',ReferenceIndices);

fprintf('\n');

TestsPassed = TestsPassed+1;

fprintf('Test 4 passed: Hungarian ordering.\n');



%% 7. Test 5 - Within-subspace rotations

K = 5;

[QLow,~] = qr(randn(K));

[QHigh,~] = qr(randn(R-K));

URotated = U*blkdiag(QLow,QHigh);

Current = GSPTB_CompareHarmonicBases( ...
    {U},{URotated},K,Opts);

CompareNumeric(Current.ProjectorLow,1,Tolerance);

CompareNumeric(Current.ProjectorHigh,1,Tolerance);

assert(mean(Current.Hungarian(:)) < 1);

TestsPassed = TestsPassed+1;

fprintf('Test 5 passed: within-subspace rotations.\n');



%% 8. Test 6 - Independent projector computations

[V,~] = qr(randn(R));

Current = GSPTB_CompareHarmonicBases( ...
    {U},{V},KValues,Opts);

[ExpectedLow,ExpectedHigh] = ...
    ExplicitProjectorSimilarity(U,V,KValues);

MaxSyntheticLowError = CompareNumeric( ...
    Current.ProjectorLow,ExpectedLow,Tolerance);

MaxSyntheticHighError = CompareNumeric( ...
    Current.ProjectorHigh,ExpectedHigh,Tolerance);

CompareNumeric( ...
    Current.ProjectorLowDistance, ...
    1-ExpectedLow,Tolerance);

CompareNumeric( ...
    Current.ProjectorHighDistance, ...
    1-ExpectedHigh,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 6 passed: independent projectors.\n');



%% 9. Test 7 - Complementary-subspace identity

Low = Current.ProjectorLow(1,1:R-1);

High = Current.ProjectorHigh(1,1:R-1);

LowDistance = (1:R-1).*(1-Low);

HighDistance = (R-(1:R-1)).*(1-High);

MaxComplementaryError = CompareNumeric( ...
    LowDistance,HighDistance,Tolerance);

assert(isnan(Current.ProjectorHigh(1,R)));

CompareNumeric(Current.ProjectorLow(1,R), ...
    1,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 7 passed: complementary identity.\n');



%% 10. Test 8 - Multiple subjects and conditions

UBase = {U;V};

UAlt = {U,V,URotated; ...
        V,U,UPermuted};

MultiOpts.ConditionNames = { ...
    'Identical','Alternative1','Alternative2'};

MultiOpts.HungarianReferenceOrder = false;

% Include a nonascending cutoff sequence to verify
% that the original cutoff order is retained.
CurrentK = [R,1,5,3];

Current = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,CurrentK,MultiOpts);

Historical = GSPTB_CompareStructureFunction_Original( ...
    UBase,UAlt,CurrentK,[],[],MultiOpts);

CompareHistorical(Current,Historical);

assert(isequal(size(Current.Hungarian),[2,3,R]));

assert(isequal( ...
    size(Current.HungarianReferenceIndex),[2,3,R]));

assert(isequal(size(Current.ProjectorLow),[2,4,3]));

assert(isequal(size(Current.ProjectorHigh),[2,4,3]));

assert(isequal(Current.KValues,CurrentK));

assert(isequal(Current.KValuesLow,CurrentK));

assert(isequal(Current.KValuesHigh,R-CurrentK));

assert(isequal( ...
    Current.ConditionNames,MultiOpts.ConditionNames));

% Single-subject alternative cell vectors may use
% either orientation.
A = GSPTB_CompareHarmonicBases( ...
    {U},{U,V},CurrentK);

B = GSPTB_CompareHarmonicBases( ...
    {U},{U;V},CurrentK);

assert(isequaln(A,B));

TestsPassed = TestsPassed+1;

fprintf('Test 8 passed: multidimensional inputs.\n');



%% 11. Test 9 - Optional computations

DisabledOpts.ComputeHungarian = false;

DisabledOpts.ComputeHighProjector = false;

Current = GSPTB_CompareHarmonicBases( ...
    {U},{V},KValues,DisabledOpts);

assert(all(isnan(Current.Hungarian(:))));

assert(all(isnan( ...
    Current.HungarianReferenceIndex(:))));

assert(all(isnan(Current.ProjectorHigh(:))));

assert(all(isnan(Current.ProjectorHighDistance(:))));

CompareNumeric( ...
    Current.ProjectorLow,ExpectedLow,Tolerance);

Historical = GSPTB_CompareStructureFunction_Original( ...
    {U},{V},KValues,[],[],DisabledOpts);

CompareHistorical(Current,Historical);

% Verify that the orthonormality check can be
% disabled explicitly.
UncheckedOpts.CheckOrthonormality = false;

UncheckedOpts.ComputeHungarian = false;

Current = GSPTB_CompareHarmonicBases( ...
    {2*U},{V},KValues,UncheckedOpts);

assert(all(isfinite(Current.ProjectorLow(:))));

TestsPassed = TestsPassed+1;

fprintf('Test 9 passed: optional computations.\n');



%% 12. Test 10 - Single-precision inputs

USingle = single(U);

VSingle = single(V);

Current = GSPTB_CompareHarmonicBases( ...
    {USingle},{VSingle},KValues,Opts);

Historical = GSPTB_CompareStructureFunction_Original( ...
    {USingle},{VSingle},KValues,[],[],Opts);

CompareHistorical(Current,Historical);

DoubleReference = GSPTB_CompareHarmonicBases( ...
    {double(USingle)},{double(VSingle)}, ...
    KValues,Opts);

assert(isequaln(Current,DoubleReference));

assert(isa(Current.Hungarian,'double'));

assert(isa(Current.ProjectorLow,'double'));

assert(isa(Current.ProjectorHigh,'double'));

TestsPassed = TestsPassed+1;

fprintf('Test 10 passed: input precision.\n');



%% 13. Test 11 - Empirical harmonic comparisons


%% 13.1. Load the empirical configuration

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

Cfg.Data.ToLoad = round(linspace(1,875,60));

[~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

Data = GSPTB_LoadPaper3Data(Cfg,Root);

S = Data.NumSubjects;

R = Data.NumRegions;

assert(S == 60);

assert(R == 216);

KValues = unique([5:2:R,R]);

NK = numel(KValues);

assert(NK == 107);

PropertyIndices = [1,3,5,6,7];

PropertyNames = { ...
    'FiberCount', ...
    'NormalizedFiberDensity', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};

C = numel(PropertyIndices);

fprintf('\nEmpirical validation configuration\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Structural properties: %d\n',C);

fprintf('Spectral cutoffs: %d\n',NK);


%% 13.2. Compute empirical harmonic bases

UAlt = cell(S,C);

for c = 1:C

    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyIndices(c));

    for s = 1:S

        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        [UAlt{s,c},~] = ...
            GSPTB_ComputeSortedHarmonics(L);
    end

    fprintf('Harmonics computed: %s\n', ...
        PropertyNames{c});
end

ReferenceIndex = find(PropertyIndices == 3);

UBase = UAlt(:,ReferenceIndex);

clear Data Adj L;


%% 13.3. Historical equivalence

EmpiricalOpts.ConditionNames = PropertyNames;

EmpiricalOpts.HungarianReferenceOrder = false;

CurrentTimer = tic;

Current = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,KValues,EmpiricalOpts);

CurrentRuntime = toc(CurrentTimer);

HistoricalTimer = tic;

Historical = GSPTB_CompareStructureFunction_Original( ...
    UBase,UAlt,KValues,[],[],EmpiricalOpts);

HistoricalRuntime = toc(HistoricalTimer);

CompareHistorical(Current,Historical);

fprintf('\nHistorical equivalence\n');

fprintf('Exact Hungarian values: %d\n', ...
    numel(Current.Hungarian));

fprintf('Exact low projector values: %d\n', ...
    numel(Current.ProjectorLow));

fprintf('Exact finite high projector values: %d\n', ...
    nnz(isfinite(Current.ProjectorHigh)));

fprintf('High projector NaN values: %d\n', ...
    nnz(isnan(Current.ProjectorHigh)));


%% 13.4. Independent empirical projector checks

% Explicit matrix products are evaluated at selected
% cutoffs, while the historical equivalence check
% above covers the complete cutoff trajectory.
SelectedCutoffs = [5,53,107,161,215,216];

[Found,SelectedIndices] = ...
    ismember(SelectedCutoffs,KValues);

assert(all(Found));

MaxEmpiricalLowError = 0;

MaxEmpiricalHighError = 0;

MaxEmpiricalComplementaryError = 0;

IndependentLowChecks = 0;

IndependentHighChecks = 0;

for s = 1:S

    for c = 1:C

        [Low,High] = ExplicitProjectorSimilarity( ...
            UBase{s},UAlt{s,c},SelectedCutoffs);

        CurrentLow = reshape( ...
            Current.ProjectorLow( ...
            s,SelectedIndices,c),1,[]);

        CurrentHigh = reshape( ...
            Current.ProjectorHigh( ...
            s,SelectedIndices,c),1,[]);

        Error = CompareNumeric( ...
            CurrentLow,Low,Tolerance);

        MaxEmpiricalLowError = max( ...
            MaxEmpiricalLowError,Error);

        Error = CompareNumeric( ...
            CurrentHigh,High,Tolerance);

        MaxEmpiricalHighError = max( ...
            MaxEmpiricalHighError,Error);

        IndependentLowChecks = ...
            IndependentLowChecks+numel(Low);

        IndependentHighChecks = ...
            IndependentHighChecks+nnz(isfinite(High));

        % Complementary identity at every nonterminal
        % spectral cutoff.
        Nonterminal = KValues < R;

        Low = reshape( ...
            Current.ProjectorLow(s,Nonterminal,c), ...
            1,[]);

        High = reshape( ...
            Current.ProjectorHigh(s,Nonterminal,c), ...
            1,[]);

        K = KValues(Nonterminal);

        Error = CompareNumeric( ...
            K.*(1-Low),(R-K).*(1-High),1e-10);

        MaxEmpiricalComplementaryError = max( ...
            MaxEmpiricalComplementaryError,Error);
    end
end


%% 13.5. Empirical Hungarian ordering

NonReferenceOrderedAssignments = 0;

MaxReorderingDifference = 0;

MaxMeanDifference = 0;

for s = 1:S

    for c = 1:C

        Indices = reshape( ...
            Current.HungarianReferenceIndex(s,c,:), ...
            [],1);

        Values = reshape( ...
            Current.Hungarian(s,c,:),[],1);

        assert(isequal(sort(Indices),(1:R)'));

        if ~isequal(Indices,(1:R)')

            NonReferenceOrderedAssignments = ...
                NonReferenceOrderedAssignments+1;
        end

        OrderedValues = nan(R,1);

        OrderedValues(Indices) = Values;

        MaxReorderingDifference = max( ...
            MaxReorderingDifference, ...
            max(abs(OrderedValues-Values)));

        Error = CompareNumeric( ...
            mean(OrderedValues),mean(Values), ...
            Tolerance);

        MaxMeanDifference = max( ...
            MaxMeanDifference,Error);
    end
end


%% 13.6. Empirical terminal and identity checks

CompareNumeric( ...
    Current.ProjectorLow(:,end,:), ...
    ones(S,1,C),Tolerance);

assert(all(isnan( ...
    Current.ProjectorHigh(:,end,:)),'all'));

CompareNumeric( ...
    Current.Hungarian(:,ReferenceIndex,:), ...
    ones(S,1,R),Tolerance);

CompareNumeric( ...
    Current.ProjectorLow(:,:,ReferenceIndex), ...
    ones(S,NK),Tolerance);

CompareNumeric( ...
    Current.ProjectorHigh(:,1:end-1,ReferenceIndex), ...
    ones(S,NK-1),Tolerance);

fprintf('\nIndependent empirical checks\n');

fprintf('Low projector comparisons: %d\n', ...
    IndependentLowChecks);

fprintf('High projector comparisons: %d\n', ...
    IndependentHighChecks);

fprintf('Maximum low projector error: %.12g\n', ...
    MaxEmpiricalLowError);

fprintf('Maximum high projector error: %.12g\n', ...
    MaxEmpiricalHighError);

fprintf('Maximum complementary identity error: %.12g\n', ...
    MaxEmpiricalComplementaryError);

fprintf('\nEmpirical Hungarian ordering\n');

fprintf('Total assignments: %d\n',S*C);

fprintf('Assignments not in reference order: %d\n', ...
    NonReferenceOrderedAssignments);

fprintf('Maximum harmonic reordering difference: %.12g\n', ...
    MaxReorderingDifference);

fprintf('Maximum mean similarity difference: %.12g\n', ...
    MaxMeanDifference);

fprintf('\nStructural comparison runtime\n');

fprintf('Migrated implementation: %.2f seconds\n', ...
    CurrentRuntime);

fprintf('Historical implementation: %.2f seconds\n', ...
    HistoricalRuntime);

TestsPassed = TestsPassed+1;

fprintf('\nTest 11 passed: empirical comparisons.\n');


%% 14. Test 12 - Invalid input rejection

Q = eye(4);

BadHungarianOpts = struct();

BadHungarianOpts.HungarianReferenceOrder = 1;

BadOpts1.CheckOrthonormality = 2;

BadOpts2.OrthTolerance = -1;

BadOpts3.ComputeHungarian = [true,false];

BadOpts4.ComputeHighProjector = 'yes';

BadOpts5.ConditionNames = {'A','B'};

BadOpts6.ConditionNames = {''};

BadOpts7.ConditionNames = {'A','A'};

InvalidCalls = { ...
    @() GSPTB_CompareHarmonicBases(Q,{Q},1), ...
    @() GSPTB_CompareHarmonicBases({},{Q},1), ...
    @() GSPTB_CompareHarmonicBases({Q},Q,1), ...
    @() GSPTB_CompareHarmonicBases({Q},{},1), ...
    @() GSPTB_CompareHarmonicBases({Q;Q},{Q},1), ...
    @() GSPTB_CompareHarmonicBases({Q},{eye(3)},1), ...
    @() GSPTB_CompareHarmonicBases({Q},{2*Q},1), ...
    @() GSPTB_CompareHarmonicBases({Q},{1i*Q},1), ...
    @() GSPTB_CompareHarmonicBases({Q},{nan(4)},1), ...
    @() GSPTB_CompareHarmonicBases({Q},{inf(4)},1), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},[]), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},0), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},5), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1.5), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},NaN), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},[1,1]), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,42), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadHungarianOpts),...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadOpts1), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadOpts2), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadOpts3), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadOpts4), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadOpts5), ...
    @() GSPTB_CompareHarmonicBases({Q},{Q},1,BadOpts6), ...
    @() GSPTB_CompareHarmonicBases( ...
        {Q},{Q,Q},1,BadOpts7)};

for i = 1:numel(InvalidCalls)

    AssertRejected(InvalidCalls{i},i);
end

fprintf('\nInvalid inputs rejected: %d/%d\n', ...
    numel(InvalidCalls),numel(InvalidCalls));

TestsPassed = TestsPassed+1;

fprintf('Test 12 passed: invalid inputs.\n');



%% 13. Test 13 - Corrected Hungarian reference ordering

% Remove the historical compatibility option to
% explicitly test the new default behavior.
CorrectedOpts = rmfield(EmpiricalOpts, ...
    'HungarianReferenceOrder');

Corrected = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,KValues,CorrectedOpts);

NumReferenceChecks = 0;

MaxCorrectedError = 0;

MaxMeanDifference = 0;

NumNonReferenceOrdered = 0;

for s = 1:size(UAlt,1)

    for c = 1:size(UAlt,2)

        % Independently compute the optimal assignment.
        U0 = double(UBase{s});

        U1 = double(UAlt{s,c});

        W = abs(U0'*U1).^2;

        Pairs = matchpairs(1-W,1e6);

        % Independently reconstruct the similarities
        % in reference harmonic order.
        Expected = nan(R,1);

        for p = 1:size(Pairs,1)

            Expected(Pairs(p,1)) = ...
                W(Pairs(p,1),Pairs(p,2));
        end

        % Extract the corrected and historical results.
        Observed = reshape( ...
            Corrected.Hungarian(s,c,:),[],1);

        HistoricalValues = reshape( ...
            Current.Hungarian(s,c,:),[],1);

        % Verify the corrected reference indices.
        ReferenceIndices = reshape( ...
            Corrected.HungarianReferenceIndex(s,c,:), ...
            [],1);

        if ~isequal(ReferenceIndices,(1:R)')

            NumNonReferenceOrdered = ...
                NumNonReferenceOrdered + 1;
        end

        assert(isequal(ReferenceIndices,(1:R)'), ...
            'Incorrect reference harmonic ordering.');

        % Verify exact agreement with the independent
        % reference-ordered implementation.
        assert(isequal(Observed,Expected), ...
            'Incorrect reference-ordered similarities.');

        CurrentError = max(abs(Observed-Expected));

        MaxCorrectedError = max( ...
            MaxCorrectedError,CurrentError);

        % Verify preservation of the individual
        % matched similarity values.
        assert(isequal(sort(Observed), ...
            sort(HistoricalValues)), ...
            'Matched similarity values have changed.');

        % Verify preservation of the mean similarity.
        MeanDifference = abs(mean(Observed) - ...
            mean(HistoricalValues));

        assert(MeanDifference <= Tolerance, ...
            'Mean Hungarian similarity has changed.');

        MaxMeanDifference = max( ...
            MaxMeanDifference,MeanDifference);

        NumReferenceChecks = NumReferenceChecks + 1;
    end
end

% Verify that projector similarities and distances
% are entirely unaffected by the correction.
assert(isequaln(Corrected.ProjectorLow, ...
    Current.ProjectorLow), ...
    'Low projector similarities have changed.');

assert(isequaln(Corrected.ProjectorHigh, ...
    Current.ProjectorHigh), ...
    'High projector similarities have changed.');

assert(isequaln(Corrected.ProjectorLowDistance, ...
    Current.ProjectorLowDistance), ...
    'Low projector distances have changed.');

assert(isequaln(Corrected.ProjectorHighDistance, ...
    Current.ProjectorHighDistance), ...
    'High projector distances have changed.');

fprintf('\nCorrected Hungarian ordering\n');

fprintf('Reference ordering checks: %d\n', ...
    NumReferenceChecks);

fprintf('Non-reference-ordered assignments: %d\n', ...
    NumNonReferenceOrdered);

fprintf('Maximum corrected similarity error: %.12g\n', ...
    MaxCorrectedError);

fprintf('Maximum mean similarity difference: %.12g\n', ...
    MaxMeanDifference);

fprintf('Projector similarities and distances unchanged.\n');

TestsPassed = TestsPassed + 1;

fprintf('Test 13 passed: corrected reference ordering.\n');



%% 15. Validation summary

assert(TestsPassed == NumTests);

fprintf('\n====================================\n');

fprintf('Harmonic basis validation summary\n');

fprintf('====================================\n\n');

fprintf('Tests passed: %d/%d\n', ...
    TestsPassed,NumTests);

fprintf('Empirical participants: %d\n',S);

fprintf('Empirical basis comparisons: %d\n',S*C);

fprintf('Empirical spectral cutoffs: %d\n',NK);

fprintf('Maximum synthetic low error: %.12g\n', ...
    MaxSyntheticLowError);

fprintf('Maximum synthetic high error: %.12g\n', ...
    MaxSyntheticHighError);

fprintf('Maximum synthetic complementary error: %.12g\n', ...
    MaxComplementaryError);

fprintf('Maximum empirical low error: %.12g\n', ...
    MaxEmpiricalLowError);

fprintf('Maximum empirical high error: %.12g\n', ...
    MaxEmpiricalHighError);

fprintf('Maximum empirical complementary error: %.12g\n', ...
    MaxEmpiricalComplementaryError);

fprintf('Non-reference-ordered assignments: %d/%d\n', ...
    NonReferenceOrderedAssignments,S*C);

fprintf('Corrected reference ordering checks: %d\n', ...
    NumReferenceChecks);

fprintf('Corrected non-reference-ordered assignments: %d\n', ...
    NumNonReferenceOrdered);

fprintf('Maximum corrected Hungarian error: %.12g\n', ...
    MaxCorrectedError);

fprintf('Maximum mean similarity difference: %.12g\n', ...
    MaxMeanDifference);

fprintf('Total validation time: %.2f seconds\n', ...
    toc(ValidationTimer));

fprintf('\nHarmonic basis comparison validation PASSED.\n');



%% Local function - Historical equivalence

function CompareHistorical(Current,Historical)

    Fields = { ...
        'KValues', ...
        'ConditionNames', ...
        'Hungarian', ...
        'ProjectorLow', ...
        'ProjectorHigh', ...
        'ProjectorLowDistance', ...
        'ProjectorHighDistance'};
    
    for f = 1:numel(Fields)
    
        Name = Fields{f};
    
        assert(isequaln( ...
            Current.(Name),Historical.(Name)), ...
            'Historical mismatch in field %s.',Name);
    end
end



%% Local function - Independent projector similarity

function [Low,High] = ExplicitProjectorSimilarity( ...
    U,V,KValues)

    U = double(U);
    
    V = double(V);
    
    R = size(U,2);
    
    NK = numel(KValues);
    
    Low = nan(1,NK);
    
    High = nan(1,NK);
    
    for k = 1:NK
    
        K = KValues(k);
    
        % Explicit low-frequency projection matrices.
        P0 = U(:,1:K)*U(:,1:K)';
    
        P1 = V(:,1:K)*V(:,1:K)';
    
        Low(k) = trace(P0*P1)/K;
   
        if K < R
    
            % Explicit complementary projection matrices.
            P0 = U(:,K+1:R)*U(:,K+1:R)';
    
            P1 = V(:,K+1:R)*V(:,K+1:R)';
    
            High(k) = trace(P0*P1)/(R-K);
        end
    end
end



%% Local function - Numerical comparison

function Error = CompareNumeric(A,B,Tolerance)

    assert(isequal(size(A),size(B)), ...
        'Incompatible comparison dimensions.');
    
    assert(isequal(isnan(A),isnan(B)), ...
        'Incompatible NaN patterns.');
    
    assert(~any(isinf(A(:))) && ...
        ~any(isinf(B(:))), ...
        'Infinite comparison values.');
    
    Valid = isfinite(A) & isfinite(B);
    
    if any(Valid(:))
    
        Error = max(abs( ...
            double(A(Valid))-double(B(Valid))));
    
    else
    
        Error = 0;
    end
    
    assert(Error <= Tolerance, ...
        'Error %.12g exceeds tolerance %.12g.', ...
        Error,Tolerance);
end



%% Local function - Invalid input rejection

function AssertRejected(InvalidCall,Index)

    Rejected = false;
    
    try
    
        InvalidCall();
    
    catch
    
        Rejected = true;
    end
    
    assert(Rejected, ...
        'Invalid input %d was not rejected.',Index);
end