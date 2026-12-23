% Validate_ComputeSubjectSimilarityKernel
%
% Description:
%   Validates Pearson and cosine subject similarity
%   kernels against historical expressions and
%   independent mathematical calculations.
%
%   Synthetic validation assesses numerical agreement,
%   kernel properties, invariance, degenerate feature
%   profiles, precision and invalid input handling.
%
%   Empirical validation uses individualized connectome
%   harmonics and the regional and joint feature
%   representations investigated in Paper 3, Layer 7.
%
%   Downstream validation compares nested KRR results
%   obtained from revised and historical kernels.
%
% Notes:
%   - Historical comparisons require exact agreement.
%   - Independent mathematical comparisons use
%     numerical tolerances.
%   - Empirical features are stored in single precision
%     before subject similarity kernel computation.
%   - Fourier coefficients are cached in single
%     precision, following the historical pipeline.
%   - Reduced-cohort prediction partitions are generated
%     separately from the archived full-cohort splits.
%   - Related participants are kept together during
%     reduced-cohort prediction partitioning.
%   - This is a preliminary integration validation,
%     not a complete reproduction of Layer 7.
%
% Dependencies:
%   GSPTB_ComputeSubjectSimilarityKernel
%   GSPTB_ComputeSubjectSimilarityKernel_Original
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_ComputeRegionalFeatures
%   GSPTB_ComputeJointRegionalFeatures
%   GSPTB_KernelRidgeRegression_MultiTarget



%% 1. Initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RunEmpirical = true;

RunPrediction = true;

Timer = tic;

rng(42,'twister');

Tol = 1e-12;

PSDTol = 1e-10;

TestsPassed = 0;

NumTests = 14;

Methods = {'pearson','cosine'};



%% 2. Synthetic data preparation

S = 30;

P = 100;

Features = randn(S,P)+0.5*randn(S,1);



%% 3. Test 1: Output dimensions and default method

[KerDefault,IsValid,Reason] = ...
    GSPTB_ComputeSubjectSimilarityKernel(Features);

assert(IsValid && isempty(Reason), ...
    'Default kernel computation failed.');

assert(isequal(size(KerDefault),[S,S]), ...
    'Unexpected kernel dimensions.');

assert(isa(KerDefault,'double'), ...
    'Kernel output must be double precision.');

assert(all(isfinite(KerDefault(:))), ...
    'Default kernel contains nonfinite values.');

KerPearson = ...
    GSPTB_ComputeSubjectSimilarityKernel( ...
    Features,'pearson');

assert(isequal(KerDefault,KerPearson), ...
    'Default method differs from Pearson correlation.');

KerUppercase = ...
    GSPTB_ComputeSubjectSimilarityKernel( ...
    Features,'PEARSON');

KerString = ...
    GSPTB_ComputeSubjectSimilarityKernel( ...
    Features,"Pearson");

assert(isequal(KerDefault,KerUppercase));
assert(isequal(KerDefault,KerString));

TestsPassed = TestsPassed+1;

fprintf('Test 1: Output dimensions -- PASS\n');



%% 4. Test 2: Historical Pearson agreement

SubjectCounts = [2,5,20,60];

FeatureCounts = [2,5,50,216,1000];

NumRealizations = 5;

PearsonComparisons = 0;

PearsonMaxError = 0;

for s = SubjectCounts

    for p = FeatureCounts

        for n = 1:NumRealizations

            Current = randn(s,p)+randn(s,1);

            [Ker,IsValid,Reason] = ...
                GSPTB_ComputeSubjectSimilarityKernel( ...
                Current,'pearson');

            assert(IsValid,Reason);

            Expected = ...
                GSPTB_ComputeSubjectSimilarityKernel_Original( ...
                Current,'pearson');

            assert(isequal(Ker,Expected), ...
                'Historical Pearson mismatch.');

            PearsonMaxError = max(PearsonMaxError, ...
                max(abs(Ker(:)-Expected(:))));

            PearsonComparisons = PearsonComparisons+1;
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 2: Historical Pearson agreement -- PASS\n');



%% 5. Test 3: Historical cosine agreement

CosineComparisons = 0;

CosineMaxError = 0;

for s = SubjectCounts

    for p = FeatureCounts

        for n = 1:NumRealizations

            Current = randn(s,p)+randn(s,1);

            [Ker,IsValid,Reason] = ...
                GSPTB_ComputeSubjectSimilarityKernel( ...
                Current,'cosine');

            assert(IsValid,Reason);

            Expected = ...
                GSPTB_ComputeSubjectSimilarityKernel_Original( ...
                Current,'cosine');

            assert(isequal(Ker,Expected), ...
                'Historical cosine mismatch.');

            CosineMaxError = max(CosineMaxError, ...
                max(abs(Ker(:)-Expected(:))));

            CosineComparisons = CosineComparisons+1;
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 3: Historical cosine agreement -- PASS\n');



%% 6. Test 4: Independent pairwise calculations

IndependentComparisons = 0;

IndependentMaxError = 0;

for n = 1:20

    Current = randn(S,P)+randn(S,1);

    for m = 1:numel(Methods)

        Method = Methods{m};

        [Ker,IsValid,Reason] = ...
            GSPTB_ComputeSubjectSimilarityKernel( ...
            Current,Method);

        assert(IsValid,Reason);

        Expected = IndependentKernel(Current,Method);

        Error = max(abs(Ker(:)-Expected(:)));

        assert(Error <= Tol, ...
            'Independent pairwise similarity mismatch.');

        IndependentMaxError = max( ...
            IndependentMaxError,Error);

        IndependentComparisons = ...
            IndependentComparisons+1;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 4: Independent pairwise calculations -- PASS\n');



%% 7. Test 5: Kernel properties

PropertyComparisons = 0;

SymmetryMaxError = 0;

DiagonalMaxError = 0;

RangeMaxViolation = 0;

MinimumEigenvalue = Inf;

% Include both full-rank and rank-deficient feature
% configurations.
for s = [5,30,60]

    for p = [2,5,20,100,216]

        Current = randn(s,p)+randn(s,1);

        for m = 1:numel(Methods)

            [Ker,IsValid,Reason] = ...
                GSPTB_ComputeSubjectSimilarityKernel( ...
                Current,Methods{m});

            assert(IsValid,Reason);

            [SymmetryError,DiagonalError, ...
                RangeViolation,MinEigenvalue] = ...
                CheckKernel(Ker,Tol,PSDTol);

            SymmetryMaxError = max( ...
                SymmetryMaxError,SymmetryError);

            DiagonalMaxError = max( ...
                DiagonalMaxError,DiagonalError);

            RangeMaxViolation = max( ...
                RangeMaxViolation,RangeViolation);

            MinimumEigenvalue = min( ...
                MinimumEigenvalue,MinEigenvalue);

            PropertyComparisons = ...
                PropertyComparisons+1;
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 5: Kernel properties -- PASS\n');



%% 8. Test 6: Positive scaling invariance

ScalingComparisons = 0;

ScalingMaxError = 0;

for n = 1:20

    Current = randn(S,P)+randn(S,1);

    % Independently scale each participant profile.
    Scales = 10.^(-3+6*rand(S,1));

    Scaled = Current.*Scales;

    for m = 1:numel(Methods)

        Ker = GSPTB_ComputeSubjectSimilarityKernel( ...
            Current,Methods{m});

        KerScaled = ...
            GSPTB_ComputeSubjectSimilarityKernel( ...
            Scaled,Methods{m});

        Error = max(abs(Ker(:)-KerScaled(:)));

        assert(Error <= Tol, ...
            'Positive scaling invariance failed.');

        ScalingMaxError = max(ScalingMaxError,Error);

        ScalingComparisons = ScalingComparisons+1;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 6: Positive scaling invariance -- PASS\n');



%% 9. Test 7: Additive offset effects

OffsetComparisons = 0;

PearsonOffsetMaxError = 0;

CosineOffsetMinEffect = Inf;

CosineOffsetMaxEffect = 0;

CenteredCosineMaxError = 0;

for n = 1:20

    Current = randn(S,P);

    Offsets = 5*randn(S,1);

    Shifted = Current+Offsets;

    % Pearson correlation is invariant to independent
    % additive offsets of participant feature profiles.
    Ker = GSPTB_ComputeSubjectSimilarityKernel( ...
        Current,'pearson');

    KerShifted = ...
        GSPTB_ComputeSubjectSimilarityKernel( ...
        Shifted,'pearson');

    Error = max(abs(Ker(:)-KerShifted(:)));

    assert(Error <= Tol, ...
        'Pearson offset invariance failed.');

    PearsonOffsetMaxError = max( ...
        PearsonOffsetMaxError,Error);

    % Cosine similarity is generally sensitive to
    % additive offsets.
    KerCosine = ...
        GSPTB_ComputeSubjectSimilarityKernel( ...
        Current,'cosine');

    KerShiftedCosine = ...
        GSPTB_ComputeSubjectSimilarityKernel( ...
        Shifted,'cosine');

    Effect = max(abs( ...
        KerCosine(:)-KerShiftedCosine(:)));

    assert(Effect > Tol, ...
        'Synthetic offsets did not affect cosine similarity.');

    CosineOffsetMinEffect = min( ...
        CosineOffsetMinEffect,Effect);

    CosineOffsetMaxEffect = max( ...
        CosineOffsetMaxEffect,Effect);

    % Cosine similarity of centered feature profiles
    % must reproduce Pearson correlation.
    Centered = Current-mean(Current,2);

    KerCentered = ...
        GSPTB_ComputeSubjectSimilarityKernel( ...
        Centered,'cosine');

    Error = max(abs(Ker(:)-KerCentered(:)));

    assert(Error <= Tol, ...
        'Centered cosine/Pearson identity failed.');

    CenteredCosineMaxError = max( ...
        CenteredCosineMaxError,Error);

    OffsetComparisons = OffsetComparisons+1;
end

TestsPassed = TestsPassed+1;

fprintf('Test 7: Additive offset effects -- PASS\n');



%% 10. Test 8: Identical and opposite profiles

Profile = randn(1,P);

Current = [ ...
    Profile; ...
    Profile; ...
    3*Profile; ...
    -Profile; ...
    -2*Profile];

Signs = [1;1;1;-1;-1];

Expected = Signs*Signs';

ProfileMaxError = 0;

for m = 1:numel(Methods)

    [Ker,IsValid,Reason] = ...
        GSPTB_ComputeSubjectSimilarityKernel( ...
        Current,Methods{m});

    assert(IsValid,Reason);

    Error = max(abs(Ker(:)-Expected(:)));

    assert(Error <= Tol, ...
        'Identical/opposite profile identity failed.');

    ProfileMaxError = max(ProfileMaxError,Error);
end

TestsPassed = TestsPassed+1;

fprintf('Test 8: Identical and opposite profiles -- PASS\n');



%% 11. Test 9: Degenerate feature profiles

DegenerateComparisons = 0;

% Nonzero constant profiles are invalid for Pearson
% correlation but valid for cosine similarity.
Current = Features;

Current(1,:) = 2;

CheckInvalidKernel(Current,'pearson', ...
    'Constant Pearson feature profiles.');

[Ker,IsValid,Reason] = ...
    GSPTB_ComputeSubjectSimilarityKernel( ...
    Current,'cosine');

assert(IsValid && isempty(Reason));
assert(all(isfinite(Ker(:))));

DegenerateComparisons = DegenerateComparisons+2;

% Zero profiles are invalid for both methods.
Current(1,:) = 0;

CheckInvalidKernel(Current,'pearson', ...
    'Constant Pearson feature profiles.');

CheckInvalidKernel(Current,'cosine', ...
    'Zero-norm cosine feature profiles.');

DegenerateComparisons = DegenerateComparisons+2;

% All-zero feature matrix.
Current = zeros(S,P);

CheckInvalidKernel(Current,'pearson', ...
    'Constant Pearson feature profiles.');

CheckInvalidKernel(Current,'cosine', ...
    'Zero-norm cosine feature profiles.');

DegenerateComparisons = DegenerateComparisons+2;

% Pearson correlation requires at least two features.
% Cosine similarity remains defined for nonzero scalar
% feature profiles.
Current = [1;2;-3;4];

CheckInvalidKernel(Current,'pearson', ...
    'Insufficient features for Pearson correlation.');

[Ker,IsValid,Reason] = ...
    GSPTB_ComputeSubjectSimilarityKernel( ...
    Current,'cosine');

assert(IsValid && isempty(Reason));

Expected = sign(Current)*sign(Current)';

assert(isequal(Ker,Expected));

DegenerateComparisons = DegenerateComparisons+2;

% Extremely small but nonzero feature profiles remain
% valid when their norms are numerically representable.
Current = 1e-100*Features;

[Ker,IsValid,Reason] = ...
    GSPTB_ComputeSubjectSimilarityKernel( ...
    Current,'cosine');

assert(IsValid && isempty(Reason));

Expected = GSPTB_ComputeSubjectSimilarityKernel( ...
    Features,'cosine');

assert(max(abs(Ker(:)-Expected(:))) <= Tol);

DegenerateComparisons = DegenerateComparisons+1;

TestsPassed = TestsPassed+1;

fprintf('Test 9: Degenerate feature profiles -- PASS\n');



%% 12. Test 10: Nonfinite feature configurations

NonfiniteComparisons = 0;

InvalidValues = [NaN,Inf,-Inf];

for v = InvalidValues

    Current = Features;

    Current(1,1) = v;

    for m = 1:numel(Methods)

        CheckInvalidKernel(Current,Methods{m}, ...
            'Nonfinite feature values.');

        NonfiniteComparisons = NonfiniteComparisons+1;
    end
end

% Finite input values can nevertheless produce
% nonfinite norms through numerical overflow.
Current = Features;

Current(1,:) = realmax('double');

CheckInvalidKernel(Current,'cosine', ...
    'Nonfinite cosine feature norms.');

NonfiniteComparisons = NonfiniteComparisons+1;

% Extremely small finite values can produce numerical
% zero norms through underflow.
Current = 1e-200*Features;

CheckInvalidKernel(Current,'cosine', ...
    'Zero-norm cosine feature profiles.');

NonfiniteComparisons = NonfiniteComparisons+1;

TestsPassed = TestsPassed+1;

fprintf('Test 10: Nonfinite configurations -- PASS\n');



%% 13. Test 11: Numerical precision conventions

PrecisionComparisons = 0;

PrecisionMaxError = 0;

QuantizationMaxError = zeros(1,2);

for n = 1:20

    Current = randn(S,P)+randn(S,1);

    CurrentSingle = single(Current);

    for m = 1:numel(Methods)

        Method = Methods{m};

        Inputs = {Current,CurrentSingle};

        for q = 1:numel(Inputs)

            [Ker,IsValid,Reason] = ...
                GSPTB_ComputeSubjectSimilarityKernel( ...
                Inputs{q},Method);

            assert(IsValid,Reason);

            Expected = ...
                GSPTB_ComputeSubjectSimilarityKernel_Original( ...
                double(Inputs{q}),Method);

            assert(isequal(Ker,Expected), ...
                'Historical precision convention mismatch.');

            PrecisionMaxError = max(PrecisionMaxError, ...
                max(abs(Ker(:)-Expected(:))));

            PrecisionComparisons = PrecisionComparisons+1;
        end

        % Quantization differences are descriptive:
        % single precision changes the supplied values.
        KerDouble = ...
            GSPTB_ComputeSubjectSimilarityKernel( ...
            Current,Method);

        KerSingle = ...
            GSPTB_ComputeSubjectSimilarityKernel( ...
            CurrentSingle,Method);

        Error = max(abs(KerDouble(:)-KerSingle(:)));

        QuantizationMaxError(m) = max( ...
            QuantizationMaxError(m),Error);
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 11: Numerical precision -- PASS\n');



%% 14. Test 12: Invalid inputs

InvalidCalls = { ...
    @() GSPTB_ComputeSubjectSimilarityKernel([]), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(1), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(randn(1,P)), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(randn(3,4,5)), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(Features+1i), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(int32(Features)), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(true(S,P)), ...
    @() GSPTB_ComputeSubjectSimilarityKernel({Features}), ...
    @() GSPTB_ComputeSubjectSimilarityKernel( ...
        Features,'spearman'), ...
    @() GSPTB_ComputeSubjectSimilarityKernel( ...
        Features,'euclidean'), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(Features,1), ...
    @() GSPTB_ComputeSubjectSimilarityKernel(Features,[]), ...
    @() GSPTB_ComputeSubjectSimilarityKernel( ...
        Features,{'pearson'}), ...
    @() GSPTB_ComputeSubjectSimilarityKernel( ...
        Features,["pearson","cosine"])};

for n = 1:numel(InvalidCalls)

    MustFail(InvalidCalls{n});
end

NumInvalid = numel(InvalidCalls);

TestsPassed = TestsPassed+1;

fprintf('Test 12: Invalid inputs -- PASS\n');



%% 15. Test 13: Empirical feature-to-kernel validation

if RunEmpirical

    EmpiricalTimer = tic;



    %% 15.1. Load reduced-cohort data

    Cfg = GSPTB_Paper3Config();

    % Select 60 distributed positions from the complete
    % cohort rather than restricting to its beginning.
    Cfg.Data.ToLoad = round(linspace(1,875,60));

    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    Adj = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,'NormalizedFiberDensity');

    NumSubjects = Data.NumSubjects;

    R = Data.NumRegions;

    NumSessions = numel(Cfg.Tasks.Names);

    Threshold = Cfg.Data.ScrubbingThreshold;

    TargetNames = Cfg.Behavior.Names;

    NumTargets = numel(TargetNames);

    % Retain the minimum historical cutoff, intermediate
    % cutoffs, the half-spectrum cutoff and the terminal
    % full-spectrum cutoff.
    KValues = unique([ ...
        5,round(R/4),round(R/2),round(3*R/4),R]);

    NumK = numel(KValues);

    fprintf('\nEmpirical kernel validation\n');

    fprintf('Participants: %d\n',NumSubjects);

    fprintf('Regions: %d\n',R);

    fprintf('Sessions: %d\n',NumSessions);

    fprintf('Spectral cutoffs: ');

    fprintf('%d ',KValues);

    fprintf('\n');



    %% 15.2. Prepare empirical prediction inputs

    B = zeros(NumSubjects,NumTargets);

    for t = 1:NumTargets

        B(:,t) = double( ...
            Data.FactorScores.(TargetNames{t})(:));
    end

    assert(all(isfinite(B(:))));

    FDAll = Data.FramewiseDisplacement;

    Covariates = cell(NumSessions,1);

    for session = 1:NumSessions

        RunIndices = (session-1)*2+(1:2);

        Covariates{session} = double(reshape( ...
            mean(FDAll(:,:,RunIndices),[1 3],'omitnan'), ...
            [],1));
    end

    % Generate separate family-aware partitions for
    % the reduced cohort. These are shared by all
    % historical and revised kernel comparisons.
    if RunPrediction

        PredOpts.NumOuterSplits = 5;

        PredOpts.NumInnerFolds = 3;

        PredOpts.Lambda = logspace(-4,4,25);

        PredOpts.Splits = CreateReducedSplits( ...
            Data.FamilyKernel, ...
            PredOpts.NumOuterSplits, ...
            PredOpts.NumInnerFolds);
    end



    %% 15.3. Compute individualized harmonics and
    %         cache graph Fourier coefficients

    U = cell(NumSubjects,1);

    XHatCache = cell(NumSubjects,NumSessions);

    PreprocessingTimer = tic;

    for s = 1:NumSubjects

        A = double(Adj{s});

        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,'normalized',0);

        U{s} = GSPTB_ComputeSortedHarmonics( ...
            G,Info.Order);

        for session = 1:NumSessions

            VariableName = ['X_',Cfg.Tasks.Names{session}];

            X = Data.(VariableName){s};

            RunIndices = (session-1)*2+(1:2);

            FD = FDAll(:,s,RunIndices);

            XHat = GSPTB_ComputeGraphFourierCoefficients( ...
                U{s},X,FD,Threshold);

            % Preserve the historical cache precision.
            XHatCache{s,session} = single(XHat);
        end
    end

    fprintf('Spectral preprocessing: %.2f seconds\n', ...
        toc(PreprocessingTimer));

    % Release the large input arrays after caching.
    clear Data Adj FDAll X XHat A G;



    %% 15.4. Define historical feature representations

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

    FeatureIsJoint = [false(1,7),true(1,6)];

    FeatureIsCosine = ismember(FeatureLabels,{ ...
        'Variance_Cosine', ...
        'Energy_Cosine', ...
        'LogSDI_Cosine', ...
        'CrossRegional_Cosine'});

    MaskOff = triu(true(R),1);

    MaskFull = triu(true(R),0);

    OffCrossMask = ~eye(R);

    NumEdges = nnz(MaskOff);

    FeatureDimension = [ ...
        NumEdges,NumEdges,NumEdges+R, ...
        R,R,R,R,R,R,R,R,R*(R-1),R*R];



    %% 15.5. Initialize validation summaries

    EmpiricalComparisons = 0;

    EmpiricalExactMatches = 0;

    EmpiricalMaxError = 0;

    EmpiricalIndependentMaxError = 0;

    EmpiricalSymmetryMaxError = 0;

    EmpiricalDiagonalMaxError = 0;

    EmpiricalRangeMaxViolation = 0;

    EmpiricalMinimumEigenvalue = Inf;

    EmpiricalInvalid = 0;

    TerminalJointExclusions = 0;

    FeatureValidCounts = zeros(1,NumFeatures);

    FeatureInvalidCounts = zeros(1,NumFeatures);

    FeatureMaxErrors = zeros(1,NumFeatures);

    MethodCounts = zeros(1,2);

    PredictionComparisons = 0;

    PredictionExactMatches = 0;

    PredictionScalarComparisons = 0;

    PredictionMaxError = 0;

    PredictionVectorMaxError = 0;

    PredictionTime = 0;



    %% 15.6. Compute empirical feature configurations

    for k = 1:NumK

        CutoffTimer = tic;

        K = KValues(k);

        FeaturesEmpirical = cell( ...
            NumSessions,2,NumFeatures);

        % Allocate feature matrices following the
        % historical direction-specific convention.
        for f = 1:NumFeatures

            Directions = 1:2;

            if FeatureIsJoint(f)

                Directions = 1;
            end

            for session = 1:NumSessions

                for direction = Directions

                    FeaturesEmpirical{session,direction,f} = ...
                        zeros(NumSubjects, ...
                        FeatureDimension(f),'single');
                end
            end
        end

        % Rectangular filters retaining K harmonics
        % from each end of the spectrum.
        hLow = zeros(R,1);

        hHigh = zeros(R,1);

        hLow(1:K) = 1;

        hHigh(R-K+1:R) = 1;

        Filters = {hLow,hHigh};



        %% 15.6.1. Extract regional and joint features

        for s = 1:NumSubjects

            for session = 1:NumSessions

                XBoth = cell(1,2);

                EBoth = cell(1,2);

                for direction = 1:2

                    XFiltered = ...
                        GSPTB_ReconstructFilteredSignal( ...
                        U{s},XHatCache{s,session}, ...
                        Filters{direction});

                    XBoth{direction} = XFiltered;

                    [F,C,RegionalVariance,RegionalEnergy] = ...
                        GSPTB_ComputeRegionalFeatures( ...
                        XFiltered);

                    EBoth{direction} = RegionalEnergy;

                    % Preserve the historical feature
                    % vectorization and storage precision.
                    Values = { ...
                        F(MaskOff), ...
                        C(MaskOff), ...
                        C(MaskFull), ...
                        RegionalVariance, ...
                        RegionalVariance, ...
                        RegionalEnergy, ...
                        RegionalEnergy};

                    for f = 1:7

                        FeaturesEmpirical{session,direction,f} ...
                            (s,:) = single(Values{f}(:)');
                    end
                end

                % Joint features are excluded at the
                % terminal full-spectrum cutoff.
                if K < R

                    JointOpts.ELow = EBoth{1};

                    JointOpts.EHigh = EBoth{2};

                    JointOpts.InvalidSDIPolicy = 'all';

                    [LogSDI,RegionalCross,Cross] = ...
                        GSPTB_ComputeJointRegionalFeatures( ...
                        XBoth{1},XBoth{2},JointOpts);

                    Values = { ...
                        LogSDI, ...
                        LogSDI, ...
                        RegionalCross, ...
                        RegionalCross, ...
                        Cross(OffCrossMask), ...
                        Cross(:)};

                    for f = 8:NumFeatures

                        FeaturesEmpirical{session,1,f}(s,:) = ...
                            single(Values{f-7}(:)');
                    end

                else

                    for f = 8:NumFeatures

                        FeaturesEmpirical{session,1,f}(s,:) = NaN;
                    end
                end
            end
        end



        %% 15.6.2. Validate empirical similarity kernels

        CutoffValid = 0;

        CutoffInvalid = 0;

        for session = 1:NumSessions

            for f = 1:NumFeatures

                Directions = 1:2;

                if FeatureIsJoint(f)

                    Directions = 1;
                end

                if FeatureIsCosine(f)

                    Method = 'cosine';

                    MethodIndex = 2;

                else

                    Method = 'pearson';

                    MethodIndex = 1;
                end

                for direction = Directions

                    CurrentFeatures = ...
                        FeaturesEmpirical{session,direction,f};

                    [Ker,IsValid,Reason] = ...
                        GSPTB_ComputeSubjectSimilarityKernel( ...
                        CurrentFeatures,Method);

                    % Determine validity using the
                    % historical kernel construction
                    % and exclusion conditions.
                    [Expected,HistoricalValid] = ...
                        HistoricalKernel( ...
                        CurrentFeatures,Method);

                    assert(IsValid == HistoricalValid, ...
                        ['Historical validity mismatch: ' ...
                        'K=%d, session=%d, feature=%s, ' ...
                        'direction=%d.'], ...
                        K,session,FeatureLabels{f},direction);

                    if ~IsValid

                        assert(isempty(Ker));
                        assert(~isempty(Reason));

                        if K == R && FeatureIsJoint(f)

                            TerminalJointExclusions = ...
                                TerminalJointExclusions+1;

                        else

                            EmpiricalInvalid = ...
                                EmpiricalInvalid+1;

                            FeatureInvalidCounts(f) = ...
                                FeatureInvalidCounts(f)+1;

                            CutoffInvalid = CutoffInvalid+1;

                            fprintf(['Invalid configuration: ' ...
                                'K=%d, session=%d, ' ...
                                'feature=%s, direction=%d. %s\n'], ...
                                K,session,FeatureLabels{f}, ...
                                direction,Reason);
                        end

                        continue;
                    end

                    % Exact historical comparison.
                    assert(isequal(Ker,Expected), ...
                        'Empirical historical kernel mismatch.');

                    Error = max(abs(Ker(:)-Expected(:)));

                    EmpiricalMaxError = max( ...
                        EmpiricalMaxError,Error);

                    FeatureMaxErrors(f) = max( ...
                        FeatureMaxErrors(f),Error);

                    EmpiricalComparisons = ...
                        EmpiricalComparisons+1;

                    EmpiricalExactMatches = ...
                        EmpiricalExactMatches+1;

                    FeatureValidCounts(f) = ...
                        FeatureValidCounts(f)+1;

                    MethodCounts(MethodIndex) = ...
                        MethodCounts(MethodIndex)+1;

                    CutoffValid = CutoffValid+1;

                    % Independent pairwise calculations
                    % on ten distributed participants.
                    Selected = round(linspace( ...
                        1,NumSubjects,10));

                    Independent = IndependentKernel( ...
                        CurrentFeatures(Selected,:),Method);

                    SubKernel = Ker(Selected,Selected);

                    Error = max(abs( ...
                        SubKernel(:)-Independent(:)));

                    assert(Error <= Tol, ...
                        'Independent empirical kernel mismatch.');

                    EmpiricalIndependentMaxError = max( ...
                        EmpiricalIndependentMaxError,Error);

                    % Mathematical kernel properties.
                    [SymmetryError,DiagonalError, ...
                        RangeViolation,MinEigenvalue] = ...
                        CheckKernel(Ker,Tol,PSDTol);

                    EmpiricalSymmetryMaxError = max( ...
                        EmpiricalSymmetryMaxError,SymmetryError);

                    EmpiricalDiagonalMaxError = max( ...
                        EmpiricalDiagonalMaxError,DiagonalError);

                    EmpiricalRangeMaxViolation = max( ...
                        EmpiricalRangeMaxViolation,RangeViolation);

                    EmpiricalMinimumEigenvalue = min( ...
                        EmpiricalMinimumEigenvalue,MinEigenvalue);



                    %% 15.6.3. Downstream KRR comparison

                    if RunPrediction

                        PredictionTimer = tic;

                        CurrentOpts = PredOpts;

                        CurrentOpts.Covariate = ...
                            Covariates{session};

                        [CurrentResults,CurrentPredictions] = ...
                            GSPTB_KernelRidgeRegression_MultiTarget( ...
                            Ker,B,CurrentOpts);

                        [ExpectedResults,ExpectedPredictions] = ...
                            GSPTB_KernelRidgeRegression_MultiTarget( ...
                            Expected,B,CurrentOpts);

                        % All scalar prediction results
                        % must agree exactly.
                        ResultFields = { ...
                            'R2','R2_Cova','LambdaOpt'};

                        for field = 1:numel(ResultFields)

                            Field = ResultFields{field};

                            X = CurrentResults.(Field);

                            Y = ExpectedResults.(Field);

                            assert(all(isfinite(X(:))));
                            assert(all(isfinite(Y(:))));

                            assert(isequal(X,Y), ...
                                'Downstream KRR result mismatch.');

                            Error = max(abs(X(:)-Y(:)));

                            PredictionMaxError = max( ...
                                PredictionMaxError,Error);

                            PredictionScalarComparisons = ...
                                PredictionScalarComparisons+numel(X);
                        end

                        % Verify the actual held-out
                        % prediction vectors as well.
                        for no = 1:PredOpts.NumOuterSplits

                            X = CurrentPredictions{no};

                            Y = ExpectedPredictions{no};

                            assert(all(isfinite(X(:))));
                            assert(all(isfinite(Y(:))));

                            assert(isequal(X,Y), ...
                                'Downstream prediction mismatch.');

                            Error = max(abs(X(:)-Y(:)));

                            PredictionVectorMaxError = max( ...
                                PredictionVectorMaxError,Error);
                        end

                        PredictionComparisons = ...
                            PredictionComparisons+1;

                        PredictionExactMatches = ...
                            PredictionExactMatches+1;

                        PredictionTime = PredictionTime+ ...
                            toc(PredictionTimer);
                    end
                end
            end
        end

        fprintf(['K=%d: %d valid kernels, ' ...
            '%d unexpected invalid kernels, ' ...
            '%.2f seconds\n'], ...
            K,CutoffValid,CutoffInvalid,toc(CutoffTimer));

        clear FeaturesEmpirical;
    end



    %% 15.7. Empirical validation summary

    ExpectedTerminalExclusions = ...
        NumSessions*sum(FeatureIsJoint);

    assert(TerminalJointExclusions == ...
        ExpectedTerminalExclusions, ...
        'Unexpected number of terminal joint exclusions.');

    % Expected configurations include both directions
    % for non-joint features and one direction for joint
    % features, excluding terminal joint configurations.
    ExpectedConfigurations = NumSessions*( ...
        NumK*2*sum(~FeatureIsJoint)+ ...
        (NumK-1)*sum(FeatureIsJoint));

    assert(EmpiricalComparisons+EmpiricalInvalid == ...
        ExpectedConfigurations, ...
        'Unexpected empirical configuration count.');

    assert(EmpiricalComparisons > 0, ...
        'No valid empirical kernels were obtained.');

    assert(EmpiricalExactMatches == EmpiricalComparisons);

    fprintf('\nEmpirical feature-level summary:\n');

    fprintf('%-25s %8s %8s %14s\n', ...
        'Feature','Valid','Invalid','MaxError');

    for f = 1:NumFeatures

        fprintf('%-25s %8d %8d %14.6g\n', ...
            FeatureLabels{f}, ...
            FeatureValidCounts(f), ...
            FeatureInvalidCounts(f), ...
            FeatureMaxErrors(f));
    end

    fprintf('\nEmpirical kernel summary:\n');

    fprintf('Expected configurations: %d\n', ...
        ExpectedConfigurations);

    fprintf('Valid Pearson configurations: %d\n', ...
        MethodCounts(1));

    fprintf('Valid cosine configurations: %d\n', ...
        MethodCounts(2));

    fprintf('Valid kernel configurations: %d\n', ...
        EmpiricalComparisons);

    fprintf('Unexpected invalid configurations: %d\n', ...
        EmpiricalInvalid);

    fprintf('Terminal joint exclusions: %d\n', ...
        TerminalJointExclusions);

    fprintf('Exact historical matches: %d/%d\n', ...
        EmpiricalExactMatches,EmpiricalComparisons);

    fprintf('Historical maximum error: %.9g\n', ...
        EmpiricalMaxError);

    fprintf('Independent maximum error: %.9g\n', ...
        EmpiricalIndependentMaxError);

    fprintf('Symmetry maximum error: %.9g\n', ...
        EmpiricalSymmetryMaxError);

    fprintf('Unit diagonal maximum error: %.9g\n', ...
        EmpiricalDiagonalMaxError);

    fprintf('Similarity range maximum violation: %.9g\n', ...
        EmpiricalRangeMaxViolation);

    fprintf('Minimum eigenvalue: %.9g\n', ...
        EmpiricalMinimumEigenvalue);

    TestsPassed = TestsPassed+1;

    fprintf('Test 13: Empirical kernels -- PASS\n');



    %% 16. Test 14: Downstream KRR reproducibility

    if RunPrediction

        assert(PredictionComparisons == ...
            EmpiricalComparisons);

        assert(PredictionExactMatches == ...
            PredictionComparisons);

        ExpectedScalarComparisons = ...
            PredictionComparisons* ...
            PredOpts.NumOuterSplits*NumTargets*3;

        assert(PredictionScalarComparisons == ...
            ExpectedScalarComparisons);

        fprintf('\nDownstream KRR summary:\n');

        fprintf('Outer splits: %d\n', ...
            PredOpts.NumOuterSplits);

        fprintf('Inner folds: %d\n', ...
            PredOpts.NumInnerFolds);

        fprintf('Regularization values: %d\n', ...
            numel(PredOpts.Lambda));

        fprintf('Behavioral targets: %d\n',NumTargets);

        fprintf('Prediction configurations: %d\n', ...
            PredictionComparisons);

        fprintf('Exact prediction configurations: %d/%d\n', ...
            PredictionExactMatches,PredictionComparisons);

        fprintf('Exact scalar comparisons: %d\n', ...
            PredictionScalarComparisons);

        fprintf('Prediction metric maximum error: %.9g\n', ...
            PredictionMaxError);

        fprintf('Prediction vector maximum error: %.9g\n', ...
            PredictionVectorMaxError);

        fprintf('Prediction comparison time: %.2f seconds\n', ...
            PredictionTime);

        TestsPassed = TestsPassed+1;

        fprintf('Test 14: Downstream KRR -- PASS\n');

    else

        NumTests = NumTests-1;

        fprintf('Test 14: Downstream KRR -- SKIPPED\n');
    end

    fprintf('Empirical validation time: %.2f seconds\n', ...
        toc(EmpiricalTimer));

else

    NumTests = NumTests-2;

    fprintf('Test 13: Empirical kernels -- SKIPPED\n');

    fprintf('Test 14: Downstream KRR -- SKIPPED\n');
end



%% 17. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Historical Pearson comparisons: %d\n', ...
    PearsonComparisons);

fprintf('Historical Pearson maximum error: %.9g\n', ...
    PearsonMaxError);

fprintf('Historical cosine comparisons: %d\n', ...
    CosineComparisons);

fprintf('Historical cosine maximum error: %.9g\n', ...
    CosineMaxError);

fprintf('Independent configurations: %d\n', ...
    IndependentComparisons);

fprintf('Independent maximum error: %.9g\n', ...
    IndependentMaxError);

fprintf('Kernel property configurations: %d\n', ...
    PropertyComparisons);

fprintf('Symmetry maximum error: %.9g\n', ...
    SymmetryMaxError);

fprintf('Unit diagonal maximum error: %.9g\n', ...
    DiagonalMaxError);

fprintf('Similarity range maximum violation: %.9g\n', ...
    RangeMaxViolation);

fprintf('Minimum eigenvalue: %.9g\n', ...
    MinimumEigenvalue);

fprintf('Scaling configurations: %d\n', ...
    ScalingComparisons);

fprintf('Scaling invariance maximum error: %.9g\n', ...
    ScalingMaxError);

fprintf('Offset configurations: %d\n', ...
    OffsetComparisons);

fprintf('Pearson offset maximum error: %.9g\n', ...
    PearsonOffsetMaxError);

fprintf('Cosine offset minimum effect: %.9g\n', ...
    CosineOffsetMinEffect);

fprintf('Cosine offset maximum effect: %.9g\n', ...
    CosineOffsetMaxEffect);

fprintf('Centered cosine identity maximum error: %.9g\n', ...
    CenteredCosineMaxError);

fprintf('Identical/opposite profile maximum error: %.9g\n', ...
    ProfileMaxError);

fprintf('Degenerate profile configurations: %d\n', ...
    DegenerateComparisons);

fprintf('Nonfinite/numerical norm configurations: %d\n', ...
    NonfiniteComparisons);

fprintf('Precision configurations: %d\n', ...
    PrecisionComparisons);

fprintf('Precision convention maximum error: %.9g\n', ...
    PrecisionMaxError);

fprintf('Pearson quantization maximum error: %.9g\n', ...
    QuantizationMaxError(1));

fprintf('Cosine quantization maximum error: %.9g\n', ...
    QuantizationMaxError(2));

fprintf('Invalid inputs rejected: %d\n',NumInvalid);

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



function Ker = IndependentKernel(Features,Method)
% IndependentKernel - Compute pairwise similarities
% using explicit participant-wise inner products.
%
% Inputs:
%   Features - Participant-by-feature matrix.
%   Method   - 'pearson' or 'cosine'.
%
% Outputs:
%   Ker - Independently computed similarity matrix.
%
% Notes:
%   This implementation does not call corr or perform
%   a normalized feature matrix multiplication.

    Features = double(Features);

    S = size(Features,1);

    Ker = zeros(S);

    for i = 1:S

        X = Features(i,:);

        if strcmp(Method,'pearson')

            X = X-mean(X);
        end

        for j = 1:S

            Y = Features(j,:);

            if strcmp(Method,'pearson')

                Y = Y-mean(Y);
            end

            Ker(i,j) = dot(X,Y)/(norm(X)*norm(Y));
        end
    end
end



function [SymmetryError,DiagonalError, ...
    RangeViolation,MinEigenvalue] = ...
    CheckKernel(Ker,Tol,PSDTol)
% CheckKernel - Assess mathematical properties of
% a finite subject similarity kernel.
%
% Notes:
%   Small negative eigenvalues and similarity values
%   slightly outside [-1,1] can arise from numerical
%   rounding. No correction is applied.

    assert(all(isfinite(Ker(:))));

    SymmetryError = max(abs(Ker-Ker'),[],'all');

    DiagonalError = max(abs(diag(Ker)-1));

    RangeViolation = max(0,max(abs(Ker(:)))-1);

    MinEigenvalue = min(eig((Ker+Ker')/2));

    assert(SymmetryError <= Tol, ...
        'Kernel symmetry check failed.');

    assert(DiagonalError <= Tol, ...
        'Kernel unit diagonal check failed.');

    assert(RangeViolation <= Tol, ...
        'Kernel similarity range check failed.');

    assert(MinEigenvalue >= -PSDTol, ...
        'Kernel positive-semidefiniteness check failed.');
end



function CheckInvalidKernel(Features,Method,ExpectedReason)
% CheckInvalidKernel - Verify graceful rejection of
% an invalid feature configuration.

    [Ker,IsValid,Reason] = ...
        GSPTB_ComputeSubjectSimilarityKernel( ...
        Features,Method);

    assert(isempty(Ker), ...
        'Invalid configuration returned a kernel.');

    assert(islogical(IsValid) && isscalar(IsValid));

    assert(~IsValid, ...
        'Invalid configuration was marked as valid.');

    assert(strcmp(Reason,ExpectedReason), ...
        'Unexpected invalid-configuration reason.');
end



function [Ker,IsValid] = HistoricalKernel(Features,Method)
% HistoricalKernel - Reproduce the historical kernel
% expressions and Layer 7 exclusion conditions.
%
% Notes:
%   The original script excludes nonfinite features,
%   zero cosine norms and nonfinite computed kernels.
%   No additional degeneracy checks are introduced.

    Ker = [];

    IsValid = false;

    Features = double(Features);

    if any(~isfinite(Features(:)))

        return;
    end

    if strcmp(Method,'cosine')

        Norms = sqrt(sum(Features.^2,2));

        if any(Norms <= 0)

            return;
        end
    end

    Ker = GSPTB_ComputeSubjectSimilarityKernel_Original( ...
        Features,Method);

    if any(~isfinite(Ker(:)))

        Ker = [];

        return;
    end

    IsValid = true;
end



function Splits = CreateReducedSplits( ...
    FamilyKernel,NumOuter,NumInner)
% CreateReducedSplits - Generate family-aware nested
% partitions for reduced-cohort integration validation.
%
% Inputs:
%   FamilyKernel - Binary participant family kernel.
%   NumOuter     - Number of outer splits.
%   NumInner     - Number of inner folds.
%
% Outputs:
%   Splits - Historical nested partition structure.
%
% Notes:
%   Connected family components are kept together.
%   Outer test sets contain approximately 20% of the
%   participants. Inner folds are greedily balanced
%   by participant count.
%   This helper is specific to reduced-cohort
%   validation and does not replace the production
%   partition-generation functions.

    S = size(FamilyKernel,1);

    assert(isequal(size(FamilyKernel),[S,S]));

    assert(isequal(FamilyKernel,FamilyKernel'));

    assert(all(diag(FamilyKernel) == 1));

    % Identify connected family components.
    FamilyGraph = graph(logical(FamilyKernel-eye(S)));

    FamilyID = conncomp(FamilyGraph);

    Families = unique(FamilyID);

    NumFamilies = numel(Families);

    Members = cell(1,NumFamilies);

    for f = 1:NumFamilies

        Members{f} = find(FamilyID == Families(f));
    end

    Splits.leftout = cell(1,NumOuter);

    Splits.tt = cell(1,NumOuter);

    Splits.train = cell(1,NumOuter);

    Splits.test = cell(1,NumOuter);

    TargetTestSize = round(0.2*S);

    fprintf('\nReduced-cohort prediction partitions:\n');

    fprintf('Family components: %d\n',NumFamilies);

    for no = 1:NumOuter

        % Randomize whole family components.
        Order = randperm(NumFamilies);

        OuterTest = [];

        NumSelected = 0;

        for f = Order

            OuterTest = [OuterTest,Members{f}];

            NumSelected = NumSelected+1;

            if numel(OuterTest) >= TargetTestSize

                break;
            end
        end

        OuterTest = sort(OuterTest);

        OuterTrain = setdiff(1:S,OuterTest);

        TrainingFamilies = Order(NumSelected+1:end);

        assert(numel(TrainingFamilies) >= NumInner);

        % Check outer participant and family integrity.
        assert(isempty(intersect(OuterTrain,OuterTest)));

        assert(isequal(sort([OuterTrain,OuterTest]),1:S));

        assert(~any( ...
            FamilyKernel(OuterTrain,OuterTest),'all'));

        Splits.leftout{no} = OuterTest;

        Splits.tt{no} = OuterTrain;

        Splits.train{no} = cell(1,NumInner);

        Splits.test{no} = cell(1,NumInner);

        % Assign whole training families to the
        % currently smallest inner validation fold.
        FoldMembers = cell(1,NumInner);

        FoldSizes = zeros(1,NumInner);

        for f = TrainingFamilies

            [~,FoldIndex] = min(FoldSizes);

            FoldMembers{FoldIndex} = [ ...
                FoldMembers{FoldIndex},Members{f}];

            FoldSizes(FoldIndex) = ...
                numel(FoldMembers{FoldIndex});
        end

        % Construct and validate nested partitions.
        for ni = 1:NumInner

            InnerTest = sort(FoldMembers{ni});

            InnerTrain = setdiff(OuterTrain,InnerTest);

            assert(numel(InnerTest) >= 2);

            assert(~isempty(InnerTrain));

            assert(isempty(intersect(InnerTrain,InnerTest)));

            assert(isequal( ...
                sort([InnerTrain,InnerTest]),OuterTrain));

            assert(~any( ...
                FamilyKernel(InnerTrain,InnerTest),'all'));

            assert(isempty(intersect(InnerTrain,OuterTest)));

            assert(isempty(intersect(InnerTest,OuterTest)));

            Splits.train{no}{ni} = InnerTrain;

            Splits.test{no}{ni} = InnerTest;
        end

        % Every outer training participant must occur
        % exactly once in inner validation.
        assert(isequal(sort([FoldMembers{:}]),OuterTrain));

        fprintf(['Outer %d: train=%d, test=%d, ' ...
            'inner validation sizes='], ...
            no,numel(OuterTrain),numel(OuterTest));

        fprintf('%d ',FoldSizes);

        fprintf('\n');
    end
end



function MustFail(Fun)
% MustFail - Verify rejection of an invalid function call.

    Failed = false;

    try

        Fun();

    catch

        Failed = true;
    end

    assert(Failed,'An invalid input was accepted.');
end