%% Validate_CompareStructureFunction
%
% Validation of the migrated combined structure-function
% comparison interface.
%
% The underlying structural and functional computations are
% independently validated in:
%
%   Validate_CompareHarmonicBases
%   Validate_ComputeFCSimilarity
%
% The present validation focuses on computational delegation,
% historical compatibility, corrected Hungarian ordering,
% option propagation and structural-functional dimensional
% consistency.
%
% Dependencies
% ------------
%   GSPTB_CompareStructureFunction
%   GSPTB_CompareStructureFunction_Original
%   GSPTB_CompareHarmonicBases
%   GSPTB_ComputeFCSimilarity
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeFilteredFC



%% 1. Initialization

clear;
clc;

rng(42,'twister');

TotalTimer = tic;

TestsPassed = 0;

NumTests = 9;

Tolerance = 1e-12;

fprintf('Combined structure-function comparison validation\n');

fprintf('================================================\n\n');



%% 2. Synthetic data

R = 12;

N = 3;

C = 3;

NS = 2;

ND = 2;

KValues = [1,5,9,R];

NK = numel(KValues);

UBase = cell(N,1);

UAlt = cell(N,C);

for n = 1:N

    [UBase{n},~] = qr(randn(R));

    UAlt{n,1} = UBase{n};

    for c = 2:C

        [UAlt{n,c},~] = qr(randn(R));
    end
end

FCBase = randn(R,R,N,NS,ND,NK,1);

FCAlt = randn(R,R,N,NS,ND,NK,C);

% Include an identical reference condition.
FCAlt(:,:,:,:,:,:,1) = FCBase;

% Include undefined and degenerate FC comparisons.
FCAlt(:,:,2,1,2,3,2) = NaN;

FCAlt(:,:,3,2,1,4,3) = 1;

FCBase(1,2,1,1,1,1,1) = Inf;

FCAlt(1,3,1,1,1,1,2) = NaN;

Opts = struct();

Opts.ConditionNames = {'Identical', ...
                       'Alternative1', ...
                       'Alternative2'};



%% 3. Test 1 - Structural-only comparison

Expected = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,KValues);

% Omitted FC inputs and options.
Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues);

CompareFields(Current,Expected);

assert(isempty(Current.FCSimilarity));

assert(isempty(Current.FCDistance));

% Explicitly empty FC inputs.
Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,[],[]);

CompareFields(Current,Expected);

assert(isempty(Current.FCSimilarity));

assert(isempty(Current.FCDistance));

% Explicitly empty options.
Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,[],[],[]);

CompareFields(Current,Expected);

% One omitted FC input and one explicitly empty input.
Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,[]);

CompareFields(Current,Expected);

assert(isempty(Current.FCSimilarity));

assert(isempty(Current.FCDistance));

% Structural-only comparison with explicit options.
Expected = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,KValues,Opts);

Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,[],[],Opts);

CompareFields(Current,Expected);

assert(isempty(Current.FCSimilarity));

assert(isempty(Current.FCDistance));

TestsPassed = TestsPassed+1;

fprintf('Test 1 passed: structural-only comparisons.\n');



%% 4. Test 2 - Combined comparison and delegation

ExpectedStructural = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,KValues,Opts);

[ExpectedSimilarity,ExpectedDistance] = ...
    GSPTB_ComputeFCSimilarity(FCBase,FCAlt);

Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,FCBase,FCAlt,Opts);

% Verify every structural output.
CompareFields(Current,ExpectedStructural);

% Verify the functional outputs.
assert(isequaln(Current.FCSimilarity, ...
    ExpectedSimilarity));

assert(isequaln(Current.FCDistance, ...
    ExpectedDistance));

% Verify the complete output field organization.
ExpectedFields = { ...
    'KValues'; ...
    'KValuesLow'; ...
    'KValuesHigh'; ...
    'ConditionNames'; ...
    'Hungarian'; ...
    'HungarianReferenceIndex'; ...
    'ProjectorLow'; ...
    'ProjectorHigh'; ...
    'ProjectorLowDistance'; ...
    'ProjectorHighDistance'; ...
    'FCSimilarity'; ...
    'FCDistance'};

assert(isequal(sort(fieldnames(Current)), ...
    sort(ExpectedFields)), ...
    'Unexpected output fields.');

% Verify that adding FC inputs does not change the
% structural comparison results.
StructuralOnly = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,[],[],Opts);

CompareFields(Current,ExpectedStructural);

CompareFields(StructuralOnly,ExpectedStructural);

TestsPassed = TestsPassed+1;

fprintf('Test 2 passed: combined computational delegation.\n');



%% 5. Test 3 - Historical compatibility

HistoricalOpts = Opts;

HistoricalOpts.HungarianReferenceOrder = false;

Masks = {'offdiag','full'};

NumSyntheticHistoricalFields = 0;

for m = 1:numel(Masks)

    HistoricalOpts.FCMask = Masks{m};

    Current = GSPTB_CompareStructureFunction( ...
        UBase,UAlt,KValues,FCBase,FCAlt, ...
        HistoricalOpts);

    Historical = ...
        GSPTB_CompareStructureFunction_Original( ...
        UBase,UAlt,KValues,FCBase,FCAlt, ...
        HistoricalOpts);

    NumSyntheticHistoricalFields = ...
        NumSyntheticHistoricalFields+ ...
        CompareFields(Current,Historical);

    % Also verify structural-only historical compatibility.
    Current = GSPTB_CompareStructureFunction( ...
        UBase,UAlt,KValues,[],[],HistoricalOpts);

    Historical = ...
        GSPTB_CompareStructureFunction_Original( ...
        UBase,UAlt,KValues,[],[],HistoricalOpts);

    NumSyntheticHistoricalFields = ...
        NumSyntheticHistoricalFields+ ...
        CompareFields(Current,Historical);
end

TestsPassed = TestsPassed+1;

fprintf('Test 3 passed: exact historical compatibility.\n');



%% 6. Test 4 - Corrected Hungarian ordering

% Construct a nontrivial assignment with distinct matched
% overlaps and a known reference harmonic ordering.
Theta1 = 0.15;

Theta2 = 0.45;

Rotation1 = [cos(Theta1),-sin(Theta1); ...
             sin(Theta1), cos(Theta1)];

Rotation2 = [cos(Theta2),-sin(Theta2); ...
             sin(Theta2), cos(Theta2)];

U0 = eye(4);

U1 = blkdiag(Rotation1,Rotation2);

U1 = U1(:,[3,1,4,2]);

SmallK = [1,2,4];

Corrected = GSPTB_CompareStructureFunction( ...
    {U0},{U1},SmallK);

CorrectedOpts = struct();

CorrectedOpts.HungarianReferenceOrder = true;

ExplicitCorrected = GSPTB_CompareStructureFunction( ...
    {U0},{U1},SmallK,[],[],CorrectedOpts);

CompareFields(Corrected,ExplicitCorrected);

HistoricalOpts = struct();

HistoricalOpts.HungarianReferenceOrder = false;

Compatible = GSPTB_CompareStructureFunction( ...
    {U0},{U1},SmallK,[],[],HistoricalOpts);

Historical = ...
    GSPTB_CompareStructureFunction_Original( ...
    {U0},{U1},SmallK,[],[],HistoricalOpts);

CompareFields(Compatible,Historical);

% Independently specified reference-ordered overlaps.
Expected = [cos(Theta1)^2; ...
            cos(Theta1)^2; ...
            cos(Theta2)^2; ...
            cos(Theta2)^2];

Observed = reshape(Corrected.Hungarian,[],1);

assert(max(abs(Observed-Expected)) <= Tolerance, ...
    'Incorrect reference-ordered Hungarian similarities.');

Indices = reshape( ...
    Corrected.HungarianReferenceIndex,[],1);

assert(isequal(Indices,(1:4)'), ...
    'Incorrect corrected reference indices.');

% Ensure the synthetic case actually distinguishes
% historical and corrected ordering.
assert(~isequaln(Corrected.Hungarian, ...
    Compatible.Hungarian), ...
    'Synthetic assignment does not distinguish ordering.');

% The individual matched values must be unchanged.
assert(isequaln(sort(Corrected.Hungarian(:)), ...
    sort(Compatible.Hungarian(:))));

% All other outputs must remain exactly unchanged.
CompareFields( ...
    Corrected,Compatible, ...
    {'Hungarian','HungarianReferenceIndex'});

TestsPassed = TestsPassed+1;

fprintf('Test 4 passed: corrected Hungarian ordering.\n');



%% 7. Test 5 - Optional computation flags

NumFlagConfigurations = 0;

for ComputeHungarian = [false,true]

    for ComputeHighProjector = [false,true]

        FlagOpts = Opts;

        FlagOpts.ComputeHungarian = ComputeHungarian;

        FlagOpts.ComputeHighProjector = ...
            ComputeHighProjector;

        FlagOpts.HungarianReferenceOrder = false;

        Current = GSPTB_CompareStructureFunction( ...
            UBase,UAlt,KValues,FCBase,FCAlt,FlagOpts);

        Expected = GSPTB_CompareHarmonicBases( ...
            UBase,UAlt,KValues,FlagOpts);

        CompareFields(Current,Expected);

        Historical = ...
            GSPTB_CompareStructureFunction_Original( ...
            UBase,UAlt,KValues,FCBase,FCAlt,FlagOpts);

        CompareFields(Current,Historical);

        % Disabled Hungarian computations must retain
        % their dimensions and contain only NaNs.
        if ~ComputeHungarian

            assert(all(isnan(Current.Hungarian(:))));

            assert(all(isnan( ...
                Current.HungarianReferenceIndex(:))));
        end

        % Disabled high-frequency projector computations
        % must retain their dimensions and contain NaNs.
        if ~ComputeHighProjector

            assert(all(isnan(Current.ProjectorHigh(:))));

            assert(all(isnan( ...
                Current.ProjectorHighDistance(:))));
        end

        % Structural flags must not affect FC comparisons.
        assert(isequaln(Current.FCSimilarity, ...
            ExpectedSimilarity));

        assert(isequaln(Current.FCDistance, ...
            ExpectedDistance));

        NumFlagConfigurations = NumFlagConfigurations+1;
    end
end

% Verify propagation of the orthonormality-check option.
UncheckedOpts = struct();

UncheckedOpts.CheckOrthonormality = false;

UncheckedOpts.ComputeHungarian = false;

Current = GSPTB_CompareStructureFunction( ...
    {2*eye(4)},{eye(4)},[1,2,4],[],[], ...
    UncheckedOpts);

Expected = GSPTB_CompareHarmonicBases( ...
    {2*eye(4)},{eye(4)},[1,2,4],UncheckedOpts);

CompareFields(Current,Expected);

TestsPassed = TestsPassed+1;

fprintf('Test 5 passed: optional computation flags.\n');



%% 8. Test 6 - FC mask propagation

MaskOptions = {'offdiag','full',"OFFDIAG",[]};

for m = 1:numel(MaskOptions)

    MaskOpts = Opts;

    MaskOpts.FCMask = MaskOptions{m};

    Current = GSPTB_CompareStructureFunction( ...
        UBase,UAlt,KValues,FCBase,FCAlt,MaskOpts);

    [ExpectedS,ExpectedD] = ...
        GSPTB_ComputeFCSimilarity( ...
        FCBase,FCAlt,MaskOptions{m});

    assert(isequaln(Current.FCSimilarity,ExpectedS));

    assert(isequaln(Current.FCDistance,ExpectedD));

    % The FC mask must not affect structural comparisons.
    CompareFields(Current,ExpectedStructural);
end

% Verify that omitted options produce the default FC mask.
Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,FCBase,FCAlt);

assert(isequaln(Current.FCSimilarity, ...
    ExpectedSimilarity));

assert(isequaln(Current.FCDistance, ...
    ExpectedDistance));

TestsPassed = TestsPassed+1;

fprintf('Test 6 passed: FC mask propagation.\n');



%% 9. Test 7 - Multidimensional and singleton inputs

Current = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,FCBase,FCAlt,Opts);

assert(isequal(size(Current.Hungarian), ...
    [N,C,R]));

assert(isequal(size(Current.ProjectorLow), ...
    [N,NK,C]));

assert(isequal(size(Current.ProjectorHigh), ...
    [N,NK,C]));

assert(isequal(size(Current.FCSimilarity), ...
    [N,NS,ND,NK,C]));

assert(isequal(Current.KValuesLow,KValues));

assert(isequal(Current.KValuesHigh,R-KValues));

% Single participant, multiple alternative conditions.
SingleBase = FCBase(:,:,1,:,:,:,:);

SingleAlt = FCAlt(:,:,1,:,:,:,:);

CurrentRow = GSPTB_CompareStructureFunction( ...
    UBase(1),UAlt(1,:),KValues, ...
    SingleBase,SingleAlt,Opts);

CurrentColumn = GSPTB_CompareStructureFunction( ...
    UBase(1),UAlt(1,:)',KValues, ...
    SingleBase,SingleAlt,Opts);

CompareFields(CurrentRow,CurrentColumn);

assert(isequal(size(CurrentRow.FCSimilarity), ...
    [1,NS,ND,NK,C]));

% Single participant, session, direction, cutoff
% and alternative condition.
A = FCBase(:,:,1,1,1,1,1);

B = FCAlt(:,:,1,1,1,1,2);

Current = GSPTB_CompareStructureFunction( ...
    UBase(1),UAlt(1,2),KValues(1),A,B);

Expected = GSPTB_CompareHarmonicBases( ...
    UBase(1),UAlt(1,2),KValues(1));

CompareFields(Current,Expected);

[ExpectedS,ExpectedD] = ...
    GSPTB_ComputeFCSimilarity(A,B);

assert(isscalar(Current.FCSimilarity));

assert(isscalar(Current.FCDistance));

assert(isequaln(Current.FCSimilarity,ExpectedS));

assert(isequaln(Current.FCDistance,ExpectedD));

TestsPassed = TestsPassed+1;

fprintf('Test 7 passed: multidimensional inputs.\n');



%% 10. Test 8 - Empirical combined comparison


%% 10.1. Configuration

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

Cfg = GSPTB_Paper3Config();

Cfg.Data.ToLoad = round(linspace(1,875,60));

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

Data = GSPTB_LoadPaper3Data(Cfg,Root);

N = Data.NumSubjects;

R = Geometry.NumRegions;

NS = 2;

ND = 2;

PropertyIndices = [1,3,5,6,7];

PropertyNames = {'FiberCount', ...
                 'NormalizedFiberDensity', ...
                 'MedianLength', ...
                 'MedianFA', ...
                 'MedianADC'};

ReferenceCondition = find(PropertyIndices == 3);

C = numel(PropertyIndices);

KValues = [5,54,108,162,R];

NK = numel(KValues);

Threshold = Cfg.Data.ScrubbingThreshold;

EmpiricalOpts = struct();

EmpiricalOpts.ConditionNames = PropertyNames;

HistoricalOpts = EmpiricalOpts;

HistoricalOpts.HungarianReferenceOrder = false;

fprintf('\nEmpirical validation configuration\n');

fprintf('Participants: %d\n',N);

fprintf('Regions: %d\n',R);

fprintf('Structural properties: %d\n',C);

fprintf('Sessions: %d\n',NS);

fprintf('Filtering directions: %d\n',ND);

fprintf('Spectral cutoffs: %d\n',NK);


%% 10.2. Harmonic bases

EmpiricalTimer = tic;

UAlt = cell(N,C);

for c = 1:C

    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyIndices(c));

    for n = 1:N

        A = double(Adj{n});

        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,'normalized',0);

        [UAlt{n,c},~] = ...
            GSPTB_ComputeSortedHarmonics(G,Info.Order);
    end

    clear Adj A G Info;

    fprintf('Harmonics computed: %s\n',PropertyNames{c});
end

UBase = UAlt(:,ReferenceCondition);


%% 10.3. Initialize validation diagnostics

NumEmpiricalFC = 0;

NumEmpiricalHistoricalFields = 0;

NumEmpiricalDelegatedFields = 0;

NumEmpiricalHistoricalFC = 0;

NumEmpiricalCorrectedFC = 0;

NumEmpiricalReferenceChecks = 0;

NumEmpiricalReordered = 0;

NumEmpiricalMatchedValues = 0;

NumEmpiricalLowProjectors = 0;

NumEmpiricalFiniteHighProjectors = 0;

NumEmpiricalNaNHighProjectors = 0;

MaxHungarianMeanError = 0;

MaxHungarianOrderingDifference = 0;

CorrectedRuntime = 0;

CompatibleRuntime = 0;

HistoricalRuntime = 0;


%% 10.4. Participant-wise empirical comparisons

for n = 1:N

    SubjectTimer = tic;

    % Allocate FC matrices for one participant.
    FCAlt = nan(R,R,1,NS,ND,NK,C);

    for c = 1:C

        for s = 1:NS

            if s == 1

                X = Data.X_REST1{n};

            else

                X = Data.X_REST2{n};
            end

            FD = Data.FramewiseDisplacement( ...
                :,n,(s-1)*2+(1:2));

            for k = 1:NK

                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    UAlt{n,c},X,FD,KValues(k),Threshold);

                FCAlt(:,:,1,s,1,k,c) = FL;

                FCAlt(:,:,1,s,2,k,c) = FH;

                NumEmpiricalFC = NumEmpiricalFC+2;
            end
        end
    end

    FCBase = FCAlt(:,:,:,:,:,:,ReferenceCondition);


    %% 10.4.1. Historical compatibility

    CurrentTimer = tic;

    Compatible = GSPTB_CompareStructureFunction( ...
        UBase(n),UAlt(n,:),KValues, ...
        FCBase,FCAlt,HistoricalOpts);

    CompatibleRuntime = ...
        CompatibleRuntime+toc(CurrentTimer);

    CurrentTimer = tic;

    Historical = ...
        GSPTB_CompareStructureFunction_Original( ...
        UBase(n),UAlt(n,:),KValues, ...
        FCBase,FCAlt,HistoricalOpts);

    HistoricalRuntime = ...
        HistoricalRuntime+toc(CurrentTimer);

    NumEmpiricalHistoricalFields = ...
        NumEmpiricalHistoricalFields+ ...
        CompareFields(Compatible,Historical);

    NumEmpiricalHistoricalFC = ...
        NumEmpiricalHistoricalFC+ ...
        numel(Compatible.FCSimilarity);


    %% 10.4.2. Corrected combined comparison

    CurrentTimer = tic;

    Corrected = GSPTB_CompareStructureFunction( ...
        UBase(n),UAlt(n,:),KValues, ...
        FCBase,FCAlt,EmpiricalOpts);

    CorrectedRuntime = ...
        CorrectedRuntime+toc(CurrentTimer);

    % All outputs other than Hungarian ordering must
    % remain exactly unchanged.
    CompareFields(Corrected,Compatible, ...
        {'Hungarian','HungarianReferenceIndex'});

    NumEmpiricalCorrectedFC = ...
        NumEmpiricalCorrectedFC+ ...
        numel(Corrected.FCSimilarity);

    NumEmpiricalLowProjectors = ...
        NumEmpiricalLowProjectors+ ...
        numel(Corrected.ProjectorLow);

    NumEmpiricalFiniteHighProjectors = ...
        NumEmpiricalFiniteHighProjectors+ ...
        nnz(isfinite(Corrected.ProjectorHigh));

    NumEmpiricalNaNHighProjectors = ...
        NumEmpiricalNaNHighProjectors+ ...
        nnz(isnan(Corrected.ProjectorHigh));


    %% 10.4.3. Independent computational delegation

    ExpectedStructural = GSPTB_CompareHarmonicBases( ...
        UBase(n),UAlt(n,:),KValues,EmpiricalOpts);

    NumEmpiricalDelegatedFields = ...
        NumEmpiricalDelegatedFields+ ...
        CompareFields(Corrected,ExpectedStructural);

    [ExpectedS,ExpectedD] = ...
        GSPTB_ComputeFCSimilarity(FCBase,FCAlt);

    assert(isequaln(Corrected.FCSimilarity,ExpectedS));

    assert(isequaln(Corrected.FCDistance,ExpectedD));

    NumEmpiricalDelegatedFields = ...
        NumEmpiricalDelegatedFields+2;


    %% 10.4.4. Hungarian ordering consistency

    for c = 1:C

        CorrectedValues = reshape( ...
            Corrected.Hungarian(1,c,:),[],1);

        CorrectedIndices = reshape( ...
            Corrected.HungarianReferenceIndex(1,c,:), ...
            [],1);

        HistoricalValues = reshape( ...
            Compatible.Hungarian(1,c,:),[],1);

        HistoricalIndices = reshape( ...
            Compatible.HungarianReferenceIndex(1,c,:), ...
            [],1);

        % Verify the corrected reference index ordering.
        assert(isequal(CorrectedIndices,(1:R)'));

        % Verify that the historical reference indices
        % constitute a complete permutation.
        assert(isequal(sort(HistoricalIndices),(1:R)'));

        % Reconstruct the corrected ordering independently
        % from the historical values and reference indices.
        ExpectedValues = nan(R,1);

        ExpectedValues(HistoricalIndices) = ...
            HistoricalValues;

        assert(isequaln(CorrectedValues,ExpectedValues), ...
            'Incorrect empirical Hungarian ordering.');

        % Individual matched overlaps must be unchanged.
        assert(isequaln(sort(CorrectedValues), ...
            sort(HistoricalValues)));

        CurrentMeanError = abs( ...
            mean(CorrectedValues)-mean(HistoricalValues));

        assert(CurrentMeanError <= Tolerance, ...
            'Mean Hungarian similarity has changed.');

        MaxHungarianMeanError = max( ...
            MaxHungarianMeanError,CurrentMeanError);

        CurrentOrderingDifference = max(abs( ...
            CorrectedValues-HistoricalValues));

        MaxHungarianOrderingDifference = max( ...
            MaxHungarianOrderingDifference, ...
            CurrentOrderingDifference);

        NumEmpiricalReferenceChecks = ...
            NumEmpiricalReferenceChecks+1;

        NumEmpiricalMatchedValues = ...
            NumEmpiricalMatchedValues+R;

        if ~isequal(HistoricalIndices,(1:R)')

            NumEmpiricalReordered = ...
                NumEmpiricalReordered+1;
        end
    end

    clear FCBase FCAlt Compatible Corrected Historical;

    fprintf('Subject %d/%d (HCP %d): %.2f seconds\n', ...
        n,N,Data.SubjectIndices(n),toc(SubjectTimer));
end


%% 10.5. Empirical validation summary

fprintf('\nEmpirical combined comparison summary\n');

fprintf('=====================================\n');

fprintf('Filtered FC matrices computed: %d\n', ...
    NumEmpiricalFC);

fprintf('Exact historical field comparisons: %d\n', ...
    NumEmpiricalHistoricalFields);

fprintf('Exact delegated field comparisons: %d\n', ...
    NumEmpiricalDelegatedFields);

fprintf('Exact historical FC similarities: %d\n', ...
    NumEmpiricalHistoricalFC);

fprintf('Exact historical FC distances: %d\n', ...
    NumEmpiricalHistoricalFC);

fprintf('Unchanged corrected FC similarities: %d\n', ...
    NumEmpiricalCorrectedFC);

fprintf('Unchanged corrected FC distances: %d\n', ...
    NumEmpiricalCorrectedFC);

fprintf('Unchanged low projector similarities: %d\n', ...
    NumEmpiricalLowProjectors);

fprintf('Unchanged finite high projector similarities: %d\n', ...
    NumEmpiricalFiniteHighProjectors);

fprintf('Unchanged undefined high projectors: %d\n', ...
    NumEmpiricalNaNHighProjectors);

fprintf('Hungarian reference ordering checks: %d\n', ...
    NumEmpiricalReferenceChecks);

fprintf('Non-reference-ordered historical assignments: %d\n', ...
    NumEmpiricalReordered);

fprintf('Preserved individual matched overlaps: %d\n', ...
    NumEmpiricalMatchedValues);

fprintf('Maximum Hungarian mean error: %.12g\n', ...
    MaxHungarianMeanError);

fprintf('Maximum Hungarian ordering difference: %.12g\n', ...
    MaxHungarianOrderingDifference);

fprintf('\nCombined comparison runtime\n');

fprintf('Corrected implementation: %.2f seconds\n', ...
    CorrectedRuntime);

fprintf('Compatible implementation: %.2f seconds\n', ...
    CompatibleRuntime);

fprintf('Historical implementation: %.2f seconds\n', ...
    HistoricalRuntime);

fprintf('Total empirical validation: %.2f seconds\n', ...
    toc(EmpiricalTimer));

TestsPassed = TestsPassed+1;

fprintf('\nTest 8 passed: empirical combined comparison.\n');



%% 11. Test 9 - Invalid input rejection

Q = eye(4);

A = randn(4);

B = randn(4);

BadHungarianOpts = struct();

BadHungarianOpts.HungarianReferenceOrder = 1;

BadMaskOpts = struct();

BadMaskOpts.FCMask = 'invalid';

BadNamesOpts = struct();

BadNamesOpts.ConditionNames = {'A','B'};

InvalidCalls = { ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,[]), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,[],B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,[],[],42), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,[],[],repmat(struct(),1,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,B,BadHungarianOpts), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,B,BadMaskOpts), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,B,BadNamesOpts), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,randn(3),randn(3)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,randn(4,3),randn(4,3)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,randn(4,4,2),randn(4,4,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q;Q},{Q;Q},1,A,B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},[1,2],A,B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,randn(4,4,1,1,1,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q,Q},1,A,B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,randn(4,4,1,1,1,1,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,randn(4,4,1,1,1,1,2),B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,randn(4,4,1,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,randn(4,4,1,1,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,{A},B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,1i*B), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},1,A,randn(4,4,1,1,1,1,1,2)), ...
    @() GSPTB_CompareStructureFunction( ...
        {Q},{Q},5,A,B), ...
    @() GSPTB_CompareStructureFunction( ...
        {2*Q},{Q},1,A,B)};

for i = 1:numel(InvalidCalls)

    AssertRejected(InvalidCalls{i},i);
end

fprintf('\nInvalid inputs rejected: %d/%d\n', ...
    numel(InvalidCalls),numel(InvalidCalls));

TestsPassed = TestsPassed+1;

fprintf('Test 9 passed: invalid input rejection.\n');



%% 12. Final validation summary

fprintf('\n================================================\n');

fprintf('Combined structure-function validation summary\n');

fprintf('================================================\n\n');

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Synthetic historical field comparisons: %d\n', ...
    NumSyntheticHistoricalFields);

fprintf('Structural flag configurations: %d\n', ...
    NumFlagConfigurations);

fprintf('Empirical participants: %d\n',N);

fprintf('Empirical filtered FC matrices: %d\n', ...
    NumEmpiricalFC);

fprintf('Empirical historical field comparisons: %d\n', ...
    NumEmpiricalHistoricalFields);

fprintf('Empirical delegated field comparisons: %d\n', ...
    NumEmpiricalDelegatedFields);

fprintf('Exact historical FC comparisons: %d\n', ...
    NumEmpiricalHistoricalFC);

fprintf('Unchanged corrected FC comparisons: %d\n', ...
    NumEmpiricalCorrectedFC);

fprintf('Hungarian reference ordering checks: %d\n', ...
    NumEmpiricalReferenceChecks);

fprintf('Preserved matched overlaps: %d\n', ...
    NumEmpiricalMatchedValues);

fprintf('Maximum Hungarian mean error: %.12g\n', ...
    MaxHungarianMeanError);

fprintf('Maximum Hungarian ordering difference: %.12g\n', ...
    MaxHungarianOrderingDifference);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    numel(InvalidCalls),numel(InvalidCalls));

fprintf('Total validation time: %.2f seconds\n', ...
    toc(TotalTimer));

assert(TestsPassed == NumTests, ...
    'Not all validation tests passed.');

fprintf('\nCombined structure-function validation PASSED.\n');



%% Local functions

function NumFields = CompareFields(A,B,ExcludedFields)
% Compare all fields of B against the corresponding fields
% of A, requiring exact agreement including NaN values.
%
% Additional fields in A are permitted.

    if nargin < 3

        ExcludedFields = {};
    end

    Fields = fieldnames(B);

    NumFields = 0;

    for i = 1:numel(Fields)

        Name = Fields{i};

        if any(strcmp(Name,ExcludedFields))

            continue;
        end

        assert(isfield(A,Name), ...
            'Missing output field: %s.',Name);

        assert(isequaln(A.(Name),B.(Name)), ...
            'Numerical mismatch in field: %s.',Name);

        NumFields = NumFields+1;
    end
end



function AssertRejected(Call,Index)
% Verify that an invalid function call raises an error.

    Rejected = false;

    try

        Call();

    catch

        Rejected = true;
    end

    assert(Rejected, ...
        'Invalid input %d was not rejected.',Index);
end