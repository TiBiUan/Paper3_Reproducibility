%% Validate_ComputeFCSimilarity
%
% Validation of GSPTB_ComputeFCSimilarity against independent
% mathematical computations and the historical structure-function
% comparison implementation.
%
% The validation includes synthetic and empirical FC matrices,
% both supported masks, nonfinite entries, degenerate cases,
% multidimensional inputs and numerical precision.
%
% Empirical comparisons use a reduced HCP cohort and five
% structural connectivity properties.
%
% Dependencies
% ------------
%   GSPTB_ComputeFCSimilarity
%   GSPTB_CompareStructureFunction_Original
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

NumTests = 13;

Tolerance = 1e-12;

fprintf('Functional connectivity similarity validation\n');

fprintf('=============================================\n\n');



%% 2. Test 1 - Identical FC matrices

R = 12;

F0 = randn(R);

F0 = (F0+F0')/2;

F0(1:R+1:end) = 1;

[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(F0,F0);

CompareNumeric(Similarity,1,Tolerance);

CompareNumeric(Distance,0,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 1 passed: identical FC matrices.\n');



%% 3. Test 2 - Perfect anticorrelation

[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(F0,-F0);

CompareNumeric(Similarity,-1,Tolerance);

CompareNumeric(Distance,2,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 2 passed: perfect anticorrelation.\n');



%% 4. Test 3 - Affine transformation invariance

F1 = randn(R);

F1 = (F1+F1')/2;

[ReferenceSimilarity,ReferenceDistance] = ...
    GSPTB_ComputeFCSimilarity(F0,F1);

% Positive affine transformations of both inputs.
[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity( ...
    2.5*F0+3,4.2*F1-2);

CompareNumeric(Similarity, ...
    ReferenceSimilarity,Tolerance);

CompareNumeric(Distance, ...
    ReferenceDistance,Tolerance);

% Negative scaling of one input reverses the sign.
[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(F0,-3*F1+2);

CompareNumeric(Similarity, ...
    -ReferenceSimilarity,Tolerance);

CompareNumeric(Distance, ...
    1+ReferenceSimilarity,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 3 passed: affine transformation invariance.\n');



%% 5. Test 4 - Independent Pearson correlation

Mask = triu(true(R),1);

Expected = corr(F0(Mask),F1(Mask));

[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(F0,F1);

MaxSyntheticPearsonError = CompareNumeric( ...
    Similarity,Expected,Tolerance);

CompareNumeric(Distance,1-Expected,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 4 passed: independent Pearson correlation.\n');



%% 6. Test 5 - FC masks

% Use asymmetric matrices to verify that only the
% intended upper-triangular entries are considered.
A = randn(R);

B = randn(R);

% Strict upper triangle.
MaskOff = triu(true(R),1);

ExpectedOff = corr(A(MaskOff),B(MaskOff));

[SOff,DOff] = ...
    GSPTB_ComputeFCSimilarity(A,B,'offdiag');

CompareNumeric(SOff,ExpectedOff,Tolerance);

CompareNumeric(DOff,1-ExpectedOff,Tolerance);

% Upper triangle including the diagonal.
MaskFull = triu(true(R),0);

ExpectedFull = corr(A(MaskFull),B(MaskFull));

[SFull,DFull] = ...
    GSPTB_ComputeFCSimilarity(A,B,'full');

CompareNumeric(SFull,ExpectedFull,Tolerance);

CompareNumeric(DFull,1-ExpectedFull,Tolerance);

% Modify the diagonal without changing the off-diagonal
% entries.
BModified = B;

BModified(1:R+1:end) = 100*randn(R,1);

[SModified,DModified] = ...
    GSPTB_ComputeFCSimilarity(A,BModified,'offdiag');

assert(isequaln(SModified,SOff), ...
    'Off-diagonal similarity depends on diagonal entries.');

assert(isequaln(DModified,DOff), ...
    'Off-diagonal distance depends on diagonal entries.');

% Modify the lower triangle without changing the
% upper-triangular entries.
LowerMask = tril(true(R),-1);

BModified = B;

BModified(LowerMask) = ...
    100*randn(nnz(LowerMask),1);

[SModified,DModified] = ...
    GSPTB_ComputeFCSimilarity(A,BModified,'full');

assert(isequaln(SModified,SFull), ...
    'Full-mask similarity depends on the lower triangle.');

assert(isequaln(DModified,DFull), ...
    'Full-mask distance depends on the lower triangle.');

% Verify the default mask and accepted text formats.
[SDefault,DDefault] = ...
    GSPTB_ComputeFCSimilarity(A,B);

[SEmpty,DEmpty] = ...
    GSPTB_ComputeFCSimilarity(A,B,[]);

[SString,DString] = ...
    GSPTB_ComputeFCSimilarity(A,B,"OFFDIAG");

assert(isequaln(SDefault,SOff));

assert(isequaln(DDefault,DOff));

assert(isequaln(SEmpty,SOff));

assert(isequaln(DEmpty,DOff));

assert(isequaln(SString,SOff));

assert(isequaln(DString,DOff));

TestsPassed = TestsPassed+1;

fprintf('Test 5 passed: FC masks.\n');



%% 7. Test 6 - Joint exclusion of nonfinite entries

A = F0;

B = F1;

% Introduce different nonfinite entries in the
% reference and alternative matrices.
A(1,2) = NaN;

A(1,3) = Inf;

B(1,4) = -Inf;

B(1,5) = NaN;

Masks = {'offdiag','full'};

for m = 1:numel(Masks)

    Expected = IndependentSimilarity(A,B,Masks{m});


    [Similarity,Distance] = ...
        GSPTB_ComputeFCSimilarity(A,B,Masks{m});

    CompareNumeric(Similarity,Expected,Tolerance);

    CompareNumeric(Distance,1-Expected,Tolerance);
end

TestsPassed = TestsPassed+1;

fprintf('Test 6 passed: joint nonfinite entry exclusion.\n');



%% 8. Test 7 - Insufficient valid entries

A = nan(4);

B = nan(4);

% Two jointly finite entries are insufficient.
A(1,2) = 1;

A(1,3) = 2;

B(1,2) = 2;

B(1,3) = 4;

[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(A,B);

assert(isnan(Similarity));

assert(isnan(Distance));

% A third jointly finite entry permits computation.
A(1,4) = 3;

B(1,4) = 6;

[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(A,B);

CompareNumeric(Similarity,1,Tolerance);

CompareNumeric(Distance,0,Tolerance);

% Entirely undefined FC matrices.
[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(nan(4),nan(4));

assert(isnan(Similarity));

assert(isnan(Distance));

TestsPassed = TestsPassed+1;

fprintf('Test 7 passed: insufficient valid entries.\n');



%% 9. Test 8 - Constant FC vectors

ConstantFC = ones(R);

% Constant reference.
[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(ConstantFC,F0);

assert(isnan(Similarity));

assert(isnan(Distance));

% Constant alternative.
[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(F0,ConstantFC);

assert(isnan(Similarity));

assert(isnan(Distance));

% Both matrices constant.
[Similarity,Distance] = ...
    GSPTB_ComputeFCSimilarity(ConstantFC,ConstantFC);

assert(isnan(Similarity));

assert(isnan(Distance));

% Zero-variance off-diagonal entries but nonconstant
% diagonal-inclusive entries.
A = ones(R)-eye(R);

B = 2*A;

[SOff,DOff] = ...
    GSPTB_ComputeFCSimilarity(A,B,'offdiag');

assert(isnan(SOff));

assert(isnan(DOff));

[SFull,DFull] = ...
    GSPTB_ComputeFCSimilarity(A,B,'full');

CompareNumeric(SFull,1,Tolerance);

CompareNumeric(DFull,0,Tolerance);

TestsPassed = TestsPassed+1;

fprintf('Test 8 passed: constant FC vectors.\n');



%% 10. Test 9 - Multidimensional inputs

R = 12;

N = 3;

NS = 2;

ND = 2;

NK = 4;

C = 3;

FCBase = randn(R,R,N,NS,ND,NK,1);

FCAlt = randn(R,R,N,NS,ND,NK,C);

% Introduce undefined and constant cases at specific
% positions in the multidimensional arrays.
FCAlt(:,:,2,1,2,3,1) = NaN;

FCAlt(:,:,3,2,1,4,2) = 1;

FCAlt(1,2,1,1,1,1,3) = Inf;

FCBase(1,3,1,1,1,1,1) = NaN;

ExpectedSize = [N,NS,ND,NK,C];

NumSyntheticIndependent = 0;

for m = 1:numel(Masks)

    [Similarity,Distance] = ...
        GSPTB_ComputeFCSimilarity( ...
        FCBase,FCAlt,Masks{m});

    assert(isequal(size(Similarity),ExpectedSize));

    assert(isequal(size(Distance),ExpectedSize));

    for n = 1:N

        for s = 1:NS

            for d = 1:ND

                for k = 1:NK

                    for c = 1:C

                        A = FCBase(:,:,n,s,d,k,1);

                        B = FCAlt(:,:,n,s,d,k,c);

                        Expected = IndependentSimilarity( ...
                            A,B,Masks{m});

                        CurrentError = CompareNumeric( ...
                            Similarity(n,s,d,k,c), ...
                            Expected,Tolerance);

                        CompareNumeric( ...
                            Distance(n,s,d,k,c), ...
                            1-Expected,Tolerance);

                        MaxSyntheticPearsonError = max( ...
                            MaxSyntheticPearsonError, ...
                            CurrentError);

                        NumSyntheticIndependent = ...
                            NumSyntheticIndependent+1;
                    end
                end
            end
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 9 passed: multidimensional inputs.\n');



%% 11. Test 10 - Input precision

A = single(randn(R));

B = single(randn(R));

[SSingle,DSingle] = ...
    GSPTB_ComputeFCSimilarity(A,B);

[SDouble,DDouble] = ...
    GSPTB_ComputeFCSimilarity(double(A),double(B));

assert(isa(SSingle,'double'));

assert(isa(DSingle,'double'));

assert(isequaln(SSingle,SDouble));

assert(isequaln(DSingle,DDouble));

% Mixed single- and double-precision inputs.
[SMixed,DMixed] = ...
    GSPTB_ComputeFCSimilarity(A,double(B));

assert(isequaln(SMixed,SDouble));

assert(isequaln(DMixed,DDouble));

[SMixed,DMixed] = ...
    GSPTB_ComputeFCSimilarity(double(A),B);

assert(isequaln(SMixed,SDouble));

assert(isequaln(DMixed,DDouble));

TestsPassed = TestsPassed+1;

fprintf('Test 10 passed: input precision.\n');



%% 12. Test 11 - Synthetic historical equivalence

% The harmonic bases are only required by the interface
% of the historical combined comparison function.
UBase = repmat({eye(R)},N,1);

UAlt = repmat({eye(R)},N,C);

KValues = [1,3,7,R];

HistoricalOpts.ComputeHungarian = false;

HistoricalOpts.ComputeHighProjector = false;

NumSyntheticHistorical = 0;

NumSyntheticHistoricalFinite = 0;

NumSyntheticHistoricalNaN = 0;

for m = 1:numel(Masks)

    HistoricalOpts.FCMask = Masks{m};

    Historical = ...
        GSPTB_CompareStructureFunction_Original( ...
        UBase,UAlt,KValues,FCBase,FCAlt, ...
        HistoricalOpts);

    [Similarity,Distance] = ...
        GSPTB_ComputeFCSimilarity( ...
        FCBase,FCAlt,Masks{m});

    assert(isequaln(Similarity,Historical.FCSimilarity), ...
        'Synthetic historical FC similarities differ.');

    assert(isequaln(Distance,Historical.FCDistance), ...
        'Synthetic historical FC distances differ.');

    NumSyntheticHistorical = ...
        NumSyntheticHistorical+numel(Similarity);

    NumSyntheticHistoricalFinite = ...
        NumSyntheticHistoricalFinite+ ...
        nnz(isfinite(Similarity));

    NumSyntheticHistoricalNaN = ...
        NumSyntheticHistoricalNaN+ ...
        nnz(isnan(Similarity));
end

fprintf('\nSynthetic historical comparisons: %d\n', ...
    NumSyntheticHistorical);

fprintf('Finite similarities: %d\n', ...
    NumSyntheticHistoricalFinite);

fprintf('NaN similarities: %d\n', ...
    NumSyntheticHistoricalNaN);

TestsPassed = TestsPassed+1;

fprintf('Test 11 passed: synthetic historical equivalence.\n');



%% 13. Test 12 - Empirical historical equivalence


%% 13.1. Configuration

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

fprintf('\nEmpirical validation configuration\n');

fprintf('Participants: %d\n',N);

fprintf('Regions: %d\n',R);

fprintf('Structural properties: %d\n',C);

fprintf('Sessions: %d\n',NS);

fprintf('Filtering directions: %d\n',ND);

fprintf('Spectral cutoffs: %d\n',NK);


%% 13.2. Empirical harmonic bases

EmpiricalTimer = tic;

UAlt = cell(N,C);

for c = 1:C

    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyIndices(c));

    for n = 1:N

        % Match the graph operator convention used by
        % the historical Layer 2 SF comparison.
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


%% 13.3. Initialize empirical comparison diagnostics

NumEmpiricalFC = 0;

NumEmpiricalHistorical = 0;

NumEmpiricalFinite = 0;

NumEmpiricalNaN = 0;

NumEmpiricalIndependent = 0;

NumTerminalChecks = 0;

MaxEmpiricalPearsonError = 0;

MaxEmpiricalHistoricalError = 0;

MaxTerminalError = 0;

MigratedRuntime = 0;

HistoricalRuntime = 0;

EmpiricalSimilarity = nan(N,NS,ND,NK,C,2);

HistoricalOpts.ComputeHungarian = false;

HistoricalOpts.ComputeHighProjector = false;


%% 13.4. Participant-wise empirical comparisons

for n = 1:N

    SubjectTimer = tic;

    % Allocate FC matrices for one participant only.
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

                K = KValues(k);

                [FL,FH] = GSPTB_ComputeFilteredFC( ...
                    UAlt{n,c},X,FD,K,Threshold);

                FCAlt(:,:,1,s,1,k,c) = FL;

                FCAlt(:,:,1,s,2,k,c) = FH;

                NumEmpiricalFC = NumEmpiricalFC+2;
            end
        end
    end

    % Extract the normalized fiber density reference.
    FCBase = FCAlt(:,:,:,:,:,:,ReferenceCondition);


    %% 13.4.1. Historical equivalence for both masks

    for m = 1:numel(Masks)

        HistoricalOpts.FCMask = Masks{m};

        CurrentTimer = tic;

        [Similarity,Distance] = ...
            GSPTB_ComputeFCSimilarity( ...
            FCBase,FCAlt,Masks{m});

        MigratedRuntime = ...
            MigratedRuntime+toc(CurrentTimer);

        CurrentTimer = tic;

        Historical = ...
            GSPTB_CompareStructureFunction_Original( ...
            UBase(n),UAlt(n,:),KValues, ...
            FCBase,FCAlt,HistoricalOpts);

        HistoricalRuntime = ...
            HistoricalRuntime+toc(CurrentTimer);

        % Exact historical equivalence, including NaNs.
        assert(isequaln(Similarity, ...
            Historical.FCSimilarity), ...
            'Historical FC similarity mismatch: subject %d.',n);

        assert(isequaln(Distance, ...
            Historical.FCDistance), ...
            'Historical FC distance mismatch: subject %d.',n);

        CurrentError = CompareNumeric( ...
            Similarity,Historical.FCSimilarity,0);

        MaxEmpiricalHistoricalError = max( ...
            MaxEmpiricalHistoricalError,CurrentError);

        NumEmpiricalHistorical = ...
            NumEmpiricalHistorical+numel(Similarity);

        NumEmpiricalFinite = ...
            NumEmpiricalFinite+nnz(isfinite(Similarity));

        NumEmpiricalNaN = ...
            NumEmpiricalNaN+nnz(isnan(Similarity));

        EmpiricalSimilarity(n,:,:,:,:,m) = Similarity;


        %% 13.4.2. Independent Pearson computations

        for s = 1:NS

            for d = 1:ND

                for k = 1:NK

                    A = FCBase(:,:,1,s,d,k,1);

                    for c = 1:C

                        B = FCAlt(:,:,1,s,d,k,c);

                        Expected = IndependentSimilarity( ...
                            A,B,Masks{m});

                        CurrentError = CompareNumeric( ...
                            Similarity(1,s,d,k,c), ...
                            Expected,Tolerance);

                        CompareNumeric( ...
                            Distance(1,s,d,k,c), ...
                            1-Expected,Tolerance);

                        MaxEmpiricalPearsonError = max( ...
                            MaxEmpiricalPearsonError, ...
                            CurrentError);

                        NumEmpiricalIndependent = ...
                            NumEmpiricalIndependent+1;
                    end
                end
            end
        end


        %% 13.4.3. Reference self-comparison

        ReferenceValues = ...
            Similarity(:,:,:,:,ReferenceCondition);

        CompareNumeric(ReferenceValues, ...
            ones(size(ReferenceValues)),Tolerance);


        %% 13.4.4. Terminal cutoff consistency

        % Both filtering directions retain the complete
        % harmonic basis at K=R.
        TerminalLow = Similarity(:,:,1,end,:);

        TerminalHigh = Similarity(:,:,2,end,:);

        CurrentError = CompareNumeric( ...
            TerminalLow,TerminalHigh,Tolerance);

        MaxTerminalError = max( ...
            MaxTerminalError,CurrentError);

        NumTerminalChecks = ...
            NumTerminalChecks+numel(TerminalLow);
    end

    clear FCBase FCAlt Historical Similarity Distance;

    fprintf('Subject %d/%d (HCP %d): %.2f seconds\n', ...
        n,N,Data.SubjectIndices(n),toc(SubjectTimer));
end


%% 13.5. Empirical validation summary

fprintf('\nEmpirical FC validation summary\n');

fprintf('===============================\n');

fprintf('Filtered FC matrices computed: %d\n', ...
    NumEmpiricalFC);

fprintf('Exact historical similarities: %d\n', ...
    NumEmpiricalHistorical);

fprintf('Exact historical distances: %d\n', ...
    NumEmpiricalHistorical);

fprintf('Finite historical similarities: %d\n', ...
    NumEmpiricalFinite);

fprintf('Historical NaN similarities: %d\n', ...
    NumEmpiricalNaN);

fprintf('Independent Pearson comparisons: %d\n', ...
    NumEmpiricalIndependent);

fprintf('Maximum historical similarity error: %.12g\n', ...
    MaxEmpiricalHistoricalError);

fprintf('Maximum independent Pearson error: %.12g\n', ...
    MaxEmpiricalPearsonError);

fprintf('Terminal cutoff checks: %d\n', ...
    NumTerminalChecks);

fprintf('Maximum terminal cutoff error: %.12g\n', ...
    MaxTerminalError);

fprintf('\nFC comparison runtime\n');

fprintf('Migrated implementation: %.2f seconds\n', ...
    MigratedRuntime);

fprintf('Historical combined implementation: %.2f seconds\n', ...
    HistoricalRuntime);

fprintf('Total empirical validation: %.2f seconds\n', ...
    toc(EmpiricalTimer));

TestsPassed = TestsPassed+1;

fprintf('\nTest 12 passed: empirical historical equivalence.\n');



%% 14. Test 13 - Invalid input rejection

Q = randn(4);

InvalidCalls = { ...
    @() GSPTB_ComputeFCSimilarity([],Q), ...
    @() GSPTB_ComputeFCSimilarity(Q,[]), ...
    @() GSPTB_ComputeFCSimilarity({Q},Q), ...
    @() GSPTB_ComputeFCSimilarity(Q,{Q}), ...
    @() GSPTB_ComputeFCSimilarity(1i*Q,Q), ...
    @() GSPTB_ComputeFCSimilarity(Q,1i*Q), ...
    @() GSPTB_ComputeFCSimilarity(int32(Q),Q), ...
    @() GSPTB_ComputeFCSimilarity(Q,int32(Q)), ...
    @() GSPTB_ComputeFCSimilarity( ...
        randn(4,3),randn(4,3)), ...
    @() GSPTB_ComputeFCSimilarity(Q,randn(3)), ...
    @() GSPTB_ComputeFCSimilarity(Q,randn(4,3)), ...
    @() GSPTB_ComputeFCSimilarity(Q,randn(4,4,2)), ...
    @() GSPTB_ComputeFCSimilarity(Q,randn(4,4,1,2)), ...
    @() GSPTB_ComputeFCSimilarity(Q,randn(4,4,1,1,2)), ...
    @() GSPTB_ComputeFCSimilarity(Q,randn(4,4,1,1,1,2)), ...
    @() GSPTB_ComputeFCSimilarity( ...
        randn(4,4,1,1,1,1,2), ...
        randn(4,4,1,1,1,1,2)), ...
    @() GSPTB_ComputeFCSimilarity( ...
        Q,randn(4,4,1,1,1,1,1,2)), ...
    @() GSPTB_ComputeFCSimilarity(Q,Q,'invalid'), ...
    @() GSPTB_ComputeFCSimilarity(Q,Q,42), ...
    @() GSPTB_ComputeFCSimilarity(Q,Q,{'offdiag'}), ...
    @() GSPTB_ComputeFCSimilarity(Q,Q,["full","offdiag"])};

for i = 1:numel(InvalidCalls)

    AssertRejected(InvalidCalls{i},i);
end

fprintf('\nInvalid inputs rejected: %d/%d\n', ...
    numel(InvalidCalls),numel(InvalidCalls));

TestsPassed = TestsPassed+1;

fprintf('Test 13 passed: invalid inputs.\n');



%% 15. Final validation summary

fprintf('\n=============================================\n');

fprintf('FC similarity validation summary\n');

fprintf('=============================================\n\n');

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Synthetic independent comparisons: %d\n', ...
    NumSyntheticIndependent);

fprintf('Synthetic historical comparisons: %d\n', ...
    NumSyntheticHistorical);

fprintf('Maximum synthetic Pearson error: %.12g\n', ...
    MaxSyntheticPearsonError);

fprintf('Empirical participants: %d\n',N);

fprintf('Empirical FC matrices: %d\n',NumEmpiricalFC);

fprintf('Empirical historical comparisons: %d\n', ...
    NumEmpiricalHistorical);

fprintf('Empirical independent comparisons: %d\n', ...
    NumEmpiricalIndependent);

fprintf('Maximum empirical historical error: %.12g\n', ...
    MaxEmpiricalHistoricalError);

fprintf('Maximum empirical Pearson error: %.12g\n', ...
    MaxEmpiricalPearsonError);

fprintf('Maximum terminal cutoff error: %.12g\n', ...
    MaxTerminalError);

fprintf('Total validation time: %.2f seconds\n', ...
    toc(TotalTimer));

assert(TestsPassed == NumTests, ...
    'Not all validation tests passed.');

fprintf('\nFC similarity validation PASSED.\n');



%% Local functions

function Similarity = IndependentSimilarity(A,B,MaskName)
% Independently compute Pearson similarity using corr.

    R = size(A,1);

    if strcmpi(MaskName,'offdiag')

        Mask = triu(true(R),1);

    else

        Mask = triu(true(R),0);
    end

    a = double(A(Mask));

    b = double(B(Mask));

    Valid = isfinite(a) & isfinite(b);

    a = a(Valid);

    b = b(Valid);

    if numel(a) < 3

        Similarity = NaN;

        return;
    end

    if all(a == a(1)) || all(b == b(1))

        Similarity = NaN;

        return;
    end

    Similarity = corr(a,b);
end



function MaxError = CompareNumeric(A,B,Tolerance)
% Compare numeric arrays, including their NaN patterns.

    assert(isequal(size(A),size(B)), ...
        'Array dimensions differ.');

    assert(isequal(isnan(A),isnan(B)), ...
        'NaN patterns differ.');

    assert(~any(isinf(A(:))) && ~any(isinf(B(:))), ...
        'Unexpected infinite values.');

    Valid = isfinite(A) & isfinite(B);

    if any(Valid(:))

        MaxError = max(abs(A(Valid)-B(Valid)));

    else

        MaxError = 0;
    end

    assert(MaxError <= Tolerance, ...
        'Maximum error %.12g exceeds tolerance %.12g.', ...
        MaxError,Tolerance);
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