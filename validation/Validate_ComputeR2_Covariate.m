% Validate_ComputeR2_Covariate
%
% Description:
%   Validates the covariate-adjusted coefficient of
%   determination with and without intercept inclusion.
%
%   Historical reproducibility is assessed against both
%   original implementations. Mathematical correctness
%   is independently assessed using SVD-based projection,
%   residual orthogonality and analytical identities.
%
%   Empirical validation uses all archived outer test
%   sets and inner validation folds, all four behavioral
%   targets and session-specific head-motion covariates.
%
%   The sensitivity of the adjusted coefficient of
%   determination to intercept inclusion is additionally
%   characterized across representative prediction types.
%
% Notes:
%   - No structural or functional imaging data are loaded.
%   - Empirical prediction vectors are constructed for
%     validation and are not fitted KRR predictions.
%   - Exact historical agreement is required for ordinary
%     nondegenerate double-precision inputs.
%   - Near-zero residual variance is characterized
%     separately as a numerical diagnostic.
%   - Intercept sensitivity is descriptive and does not
%     constitute a statistical hypothesis test.
%
% Dependencies:
%   GSPTB_ComputeR2_Covariate
%   GSPTB_ComputeR2_Covariate_Original
%   GSPTB_ComputeR2_Covariate_WithInt_Original
%   GSPTB_ComputeR2
%   GSPTB_Paper3Config
%   y_regress_ss



%% 1. Initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RunEmpirical = true;

Timer = tic;

rng(42,'twister');

TestsPassed = 0;

NumTests = 13;

Tol = 1e-12;

% Synthetic behavioral observations and predictions.
N = 100;

y = randn(N,1);

y_fit = 0.7*y+0.4*randn(N,1)+0.5;

% Positive synthetic covariate resembling mean FD.
cova = 0.05+0.3*rand(N,1);

Modes = [false,true];

ModeNames = {'Without intercept','With intercept'};



%% 2. Test 1: Perfect predictions and negative R2

for m = 1:numel(Modes)

    IncludeIntercept = Modes(m);

    % Perfect predictions must yield R2 = 1.
    R2 = GSPTB_ComputeR2_Covariate( ...
        y,y,cova,IncludeIntercept);

    assert(R2 == 1, ...
        'Perfect prediction did not yield R2 = 1.');

    % Reversing the sign of the observed values produces
    % poor predictive performance after residualization.
    R2 = GSPTB_ComputeR2_Covariate( ...
        -y,y,cova,IncludeIntercept);

    assert(R2 < 0, ...
        'Reversed predictions did not yield negative R2.');
end

TestsPassed = TestsPassed+1;

fprintf('Test 1: Perfect and negative predictions -- PASS\n');



%% 3. Test 2: Historical no-intercept agreement

SampleSizes = [10,50,100,175,234,875];

NumRealizations = 20;

SyntheticNoIntCount = 0;

SyntheticNoIntError = 0;

for n = 1:numel(SampleSizes)

    for r = 1:NumRealizations

        Actual = randn(SampleSizes(n),1);

        Fit = 0.5*Actual+randn(SampleSizes(n),1);

        C = rand(SampleSizes(n),1);

        % Compare explicit no-intercept mode against the
        % original Paper 3 implementation.
        Expected = GSPTB_ComputeR2_Covariate_Original( ...
            Fit,Actual,C);

        R2 = GSPTB_ComputeR2_Covariate( ...
            Fit,Actual,C,false);

        assert(isequal(R2,Expected), ...
            'Historical no-intercept mismatch.');

        % The default behavior must be identical.
        R2Default = GSPTB_ComputeR2_Covariate( ...
            Fit,Actual,C);

        assert(isequal(R2Default,R2), ...
            'Default residualization convention mismatch.');

        SyntheticNoIntError = max( ...
            SyntheticNoIntError,abs(R2-Expected));

        SyntheticNoIntCount = SyntheticNoIntCount+1;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 2: Historical no-intercept agreement -- PASS\n');



%% 4. Test 3: Historical intercept-inclusive agreement

SyntheticWithIntCount = 0;

SyntheticWithIntError = 0;

for n = 1:numel(SampleSizes)

    for r = 1:NumRealizations

        Actual = randn(SampleSizes(n),1);

        Fit = 0.5*Actual+randn(SampleSizes(n),1);

        C = rand(SampleSizes(n),1);

        % Compare explicit intercept-inclusive mode
        % against the historical alternative.
        Expected = ...
            GSPTB_ComputeR2_Covariate_WithInt_Original( ...
            Fit,Actual,C);

        R2 = GSPTB_ComputeR2_Covariate( ...
            Fit,Actual,C,true);

        assert(isequal(R2,Expected), ...
            'Historical intercept-inclusive mismatch.');

        SyntheticWithIntError = max( ...
            SyntheticWithIntError,abs(R2-Expected));

        SyntheticWithIntCount = SyntheticWithIntCount+1;
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 3: Historical intercept agreement -- PASS\n');



%% 5. Test 4: Independent SVD-based residualization

SVDMaxError = 0;

SVDConfigurations = 0;

NumCovariates = [1,2,5];

for p = 1:numel(NumCovariates)

    for r = 1:NumRealizations

        C = randn(N,NumCovariates(p));

        Actual = randn(N,1);

        Fit = Actual+0.5*randn(N,1);

        for m = 1:numel(Modes)

            IncludeIntercept = Modes(m);

            X = MakeDesign(C,IncludeIntercept);

            % Independently residualize both vectors
            % using the SVD-defined column space.
            Residuals = ResidualizeSVD( ...
                [Fit,Actual],X);

            Expected = GSPTB_ComputeR2( ...
                Residuals(:,1),Residuals(:,2));

            R2 = GSPTB_ComputeR2_Covariate( ...
                Fit,Actual,C,IncludeIntercept);

            Error = abs(R2-Expected);

            assert(Error < Tol, ...
                'Independent SVD residualization mismatch.');

            SVDMaxError = max(SVDMaxError,Error);

            SVDConfigurations = SVDConfigurations+1;
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 4: Independent SVD residualization -- PASS\n');



%% 6. Test 5: Residual orthogonality

OrthogonalityMaxError = 0;

ResidualMeanMaxError = 0;

ResidualSVDMaxError = 0;

C = [cova,randn(N,2)];

for m = 1:numel(Modes)

    IncludeIntercept = Modes(m);

    X = MakeDesign(C,IncludeIntercept);

    Y = [y_fit,y];

    % Recover residuals from the historical QR-based
    % regression and compare them against SVD projection.
    Residuals = zeros(size(Y));

    for t = 1:size(Y,2)

        [~,Residuals(:,t)] = ...
            y_regress_ss(Y(:,t),X);
    end

    ResidualsSVD = ResidualizeSVD(Y,X);

    % Residuals must be orthogonal to the design matrix.
    Error = norm(X'*Residuals,'fro') / ...
        (norm(X,'fro')*norm(Residuals,'fro'));

    assert(Error < Tol, ...
        'Residuals are not orthogonal to the design.');

    OrthogonalityMaxError = max( ...
        OrthogonalityMaxError,Error);

    % Compare the actual residual vectors.
    Error = norm(Residuals-ResidualsSVD,'fro') / ...
        norm(Y,'fro');

    assert(Error < Tol, ...
        'QR and SVD residual vectors differ.');

    ResidualSVDMaxError = max( ...
        ResidualSVDMaxError,Error);

    % With an intercept, residual means must vanish
    % up to floating-point precision.
    if IncludeIntercept

        Error = max(abs(mean(Residuals,1)));

        assert(Error < Tol, ...
            'Intercept-inclusive residuals are not centered.');

        ResidualMeanMaxError = max( ...
            ResidualMeanMaxError,Error);
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 5: Residual orthogonality -- PASS\n');



%% 7. Test 6: Intercept and offset invariance

Offsets = [-10,-2,0,2,10];

OffsetInvarianceError = 0;

Reference = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,cova,true);

% Intercept-inclusive residualization must remove
% independent constant offsets from both vectors.
for a = 1:numel(Offsets)

    for b = 1:numel(Offsets)

        R2 = GSPTB_ComputeR2_Covariate( ...
            y_fit+Offsets(a), ...
            y+Offsets(b),cova,true);

        Error = abs(R2-Reference);

        assert(Error < Tol, ...
            'Intercept-inclusive offset invariance failed.');

        OffsetInvarianceError = max( ...
            OffsetInvarianceError,Error);
    end
end

% Adding an intercept explicitly to the supplied
% design must be equivalent to using the option.
R2Explicit = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,[ones(N,1),cova],false);

assert(isequal(R2Explicit,Reference), ...
    'Explicit intercept and intercept option differ.');

% Without an intercept, prediction offsets are
% generally not removed.
R2NoInt = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,cova,false);

R2NoIntShift = GSPTB_ComputeR2_Covariate( ...
    y_fit+10,y,cova,false);

NoIntOffsetDifference = R2NoIntShift-R2NoInt;

assert(abs(NoIntOffsetDifference) > Tol, ...
    'Expected no-intercept offset sensitivity was absent.');

TestsPassed = TestsPassed+1;

fprintf('Test 6: Intercept and offset invariance -- PASS\n');



%% 8. Test 7: Centered and uncentered covariates

C = [cova,randn(N,2)];

CCentered = C-mean(C,1);

% With an intercept, centering the covariates does
% not change the column space of the design.
R2Raw = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,C,true);

R2Centered = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,CCentered,true);

CenteredCovariateError = abs(R2Raw-R2Centered);

assert(CenteredCovariateError < Tol, ...
    'Intercept-inclusive covariate centering mismatch.');

% With centered covariates, the intercept removes
% only the residual mean component.
[~,FitResidual] = y_regress_ss(y_fit,CCentered);

[~,ActualResidual] = y_regress_ss(y,CCentered);

Expected = GSPTB_ComputeR2( ...
    FitResidual-mean(FitResidual), ...
    ActualResidual-mean(ActualResidual));

CenteredIdentityError = abs(R2Centered-Expected);

assert(CenteredIdentityError < Tol, ...
    'Centered covariate identity failed.');

% Record the effect of centering without an intercept.
R2NoIntRaw = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,C,false);

R2NoIntCentered = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,CCentered,false);

NoIntCenteringDifference = ...
    R2NoIntCentered-R2NoIntRaw;

TestsPassed = TestsPassed+1;

fprintf('Test 7: Centered covariates -- PASS\n');



%% 9. Test 8: Multiple and rank-deficient covariates

C = [cova,randn(N,1)];

Designs = { ...
    C, ...
    [C,C(:,1)], ...
    [C,2*C(:,1)], ...
    [C,C(:,1)+C(:,2)], ...
    [C,zeros(N,1)], ...
    [C,ones(N,1)], ...
    [C,ones(N,2)], ...
    zeros(N,1)};

RankDeficientMaxError = 0;

RankConfigurations = 0;

for d = 1:numel(Designs)

    for m = 1:numel(Modes)

        IncludeIntercept = Modes(m);

        X = MakeDesign(Designs{d},IncludeIntercept);

        % Independent reference supporting rank
        % deficiency and zero-rank design matrices.
        Residuals = ResidualizeSVD([y_fit,y],X);

        Expected = GSPTB_ComputeR2( ...
            Residuals(:,1),Residuals(:,2));

        R2 = GSPTB_ComputeR2_Covariate( ...
            y_fit,y,Designs{d},IncludeIntercept);

        Error = abs(R2-Expected);

        assert(Error < Tol, ...
            'Rank-deficient design mismatch.');

        RankDeficientMaxError = max( ...
            RankDeficientMaxError,Error);

        RankConfigurations = RankConfigurations+1;
    end
end

% A zero covariate without an intercept must be
% equivalent to unadjusted R2.
R2 = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,zeros(N,1),false);

Expected = GSPTB_ComputeR2(y_fit,y);

assert(isequal(R2,Expected), ...
    'Zero covariate changed unadjusted R2.');

TestsPassed = TestsPassed+1;

fprintf('Test 8: Rank-deficient covariates -- PASS\n');



%% 10. Test 9: Residual variance diagnostics


%% 10.1. Exactly zero residual variance

for m = 1:numel(Modes)

    IncludeIntercept = Modes(m);

    % Zero observed values have exactly zero residual
    % variance under either residualization convention.
    R2 = GSPTB_ComputeR2_Covariate( ...
        y_fit,zeros(N,1),cova,IncludeIntercept);

    assert(isnan(R2), ...
        'Zero residual variance did not yield NaN.');
end

% Constant observations without any effective
% covariate also have exactly zero residual variance.
R2 = GSPTB_ComputeR2_Covariate( ...
    y_fit,ones(N,1),zeros(N,1),false);

assert(isnan(R2), ...
    'Constant residuals did not yield NaN.');



%% 10.2. Near-zero residual variance

fprintf('\nResidual variance diagnostics:\n');

NoiseLevels = [1,1e-4,1e-8,1e-12,1e-15,0];

C = cova;

Noise = randn(N,1);

FitNoise = randn(N,1);

NumDiagnosticConfigurations = 0;

for m = 1:numel(Modes)

    IncludeIntercept = Modes(m);

    X = MakeDesign(C,IncludeIntercept);

    fprintf('\n%s:\n',ModeNames{m});

    fprintf('%12s %15s %15s %15s\n', ...
        'Noise level','Residual SS','Relative norm','R2');

    for k = 1:numel(NoiseLevels)

        Sigma = NoiseLevels(k);

        % Construct observations increasingly dominated
        % by the supplied covariate.
        Actual = 2*C+Sigma*Noise;

        Fit = 2*C+0.1*FitNoise;

        % Add an intercept only when it is included
        % in the residualization design.
        if IncludeIntercept

            Actual = Actual+3;

            Fit = Fit+3;
        end

        [~,Residual] = y_regress_ss(Actual,X);

        ResidualSS = sum( ...
            (Residual-mean(Residual)).^2);

        RelativeNorm = norm(Residual)/norm(Actual);

        R2 = GSPTB_ComputeR2_Covariate( ...
            Fit,Actual,C,IncludeIntercept);

        fprintf('%12.3g %15.6g %15.6g %15.6g\n', ...
            Sigma,ResidualSS,RelativeNorm,R2);

        NumDiagnosticConfigurations = ...
            NumDiagnosticConfigurations+1;
    end
end

% Near-degenerate cases are diagnostic only.
% Their R2 values are not required to be finite or
% to agree with an arbitrary numerical threshold.
TestsPassed = TestsPassed+1;

fprintf('\nTest 9: Residual variance diagnostics -- PASS\n');



%% 11. Test 10: Orientation and precision

OrientationConfigurations = 0;

PrecisionConfigurations = 0;

PrecisionMaxError = 0;

for m = 1:numel(Modes)

    IncludeIntercept = Modes(m);

    Reference = GSPTB_ComputeR2_Covariate( ...
        y_fit,y,cova,IncludeIntercept);

    % Verify mixed row and column vector orientations.
    FitVectors = {y_fit,y_fit'};

    ActualVectors = {y,y'};

    for a = 1:2

        for b = 1:2

            R2 = GSPTB_ComputeR2_Covariate( ...
                FitVectors{a},ActualVectors{b}, ...
                cova,IncludeIntercept);

            assert(isequal(R2,Reference), ...
                'Vector orientation changed the result.');

            OrientationConfigurations = ...
                OrientationConfigurations+1;
        end
    end

    % Verify every combination of single and double
    % precision for the three numerical inputs.
    FitVectors = {double(y_fit),single(y_fit)};

    ActualVectors = {double(y),single(y)};

    Covariates = {double(cova),single(cova)};

    for a = 1:2

        for b = 1:2

            for c = 1:2

                Fit = FitVectors{a};

                Actual = ActualVectors{b};

                C = Covariates{c};

                Expected = HistoricalR2( ...
                    double(Fit),double(Actual), ...
                    double(C),IncludeIntercept);

                R2 = GSPTB_ComputeR2_Covariate( ...
                    Fit,Actual,C,IncludeIntercept);

                assert(isa(R2,'double'), ...
                    'R2 was not returned in double precision.');

                assert(isequal(R2,Expected), ...
                    'Numerical precision convention mismatch.');

                PrecisionMaxError = max( ...
                    PrecisionMaxError,abs(R2-Expected));

                PrecisionConfigurations = ...
                    PrecisionConfigurations+1;
            end
        end
    end
end

TestsPassed = TestsPassed+1;

fprintf('Test 10: Orientation and precision -- PASS\n');



%% 12. Test 11: Invalid inputs

InvalidCalls = { ...
    @() GSPTB_ComputeR2_Covariate([],[],[]), ...
    @() GSPTB_ComputeR2_Covariate(1,1,1), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y(1:end-1),cova), ...
    @() GSPTB_ComputeR2_Covariate(ones(2),ones(2),cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova'), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova(1:end-1)), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,[]), ...
    @() GSPTB_ComputeR2_Covariate(y_fit+NaN,y,cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y+NaN,cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova+NaN), ...
    @() GSPTB_ComputeR2_Covariate(y_fit+Inf,y,cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y+Inf,cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova+Inf), ...
    @() GSPTB_ComputeR2_Covariate(y_fit+1i,y,cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y+1i,cova), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova+1i), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,int32(cova)), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova,1), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova,[]), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova,[true,false]), ...
    @() GSPTB_ComputeR2_Covariate(y_fit,y,cova,'true')};

for k = 1:numel(InvalidCalls)

    MustFail(InvalidCalls{k});
end

NumInvalid = numel(InvalidCalls);

TestsPassed = TestsPassed+1;

fprintf('Test 11: Invalid inputs -- PASS\n');



%% 13. Test 12: Empirical historical reproducibility

if RunEmpirical


    %% 13.1. Load archived partitions and behavioral data

    fprintf('\nEmpirical covariate-adjusted R2 validation\n');

    Cfg = GSPTB_Paper3Config();

    Loaded = load(fullfile(Root, ...
        'Paper3_PredictionSplits.mat'), ...
        'PredSplits','SplitInfo');

    Splits = Loaded.PredSplits;

    SplitInfo = Loaded.SplitInfo;

    % Load and verify participant identifiers.
    Subjects = load(fullfile(Root, ...
        'Subject_Indices.mat'),'Subject_Indices');

    SubjectIndices = Subjects.Subject_Indices(:);

    NumSubjects = numel(SubjectIndices);

    assert(isequal(SubjectIndices, ...
        SplitInfo.SubjectIndices(:)), ...
        'Participant ordering differs from the archive.');

    % Load behavioral factor scores.
    Behavior = load(fullfile(Root,'Factor_Scores.mat'), ...
        'Factor_Scores');

    B = double(Behavior.Factor_Scores);

    TargetNames = Cfg.Behavior.Names;

    NumTargets = numel(TargetNames);

    assert(isequal(size(B),[NumSubjects,NumTargets]), ...
        'Unexpected behavioral score dimensions.');

    assert(all(isfinite(B(:))), ...
        'Behavioral targets contain nonfinite values.');


    %% 13.2. Load session-specific head-motion covariates

    Motion = load(fullfile(Root, ...
        'FramewiseDisplacement.mat'), ...
        'FramewiseDisplacement');

    FDAll = Motion.FramewiseDisplacement;

    assert(isequal(size(FDAll), ...
        [1194,NumSubjects,4]), ...
        'Unexpected framewise displacement dimensions.');

    % Preserve the historical Layer 7 FD convention.
    % Average over all available frames and both runs
    % of the corresponding resting-state session.
    Covariate = cell(1,2);

    Covariate{1} = reshape( ...
        mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

    Covariate{2} = reshape( ...
        mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);

    clear Motion FDAll;

    SessionNames = {'REST1','REST2'};

    NumSessions = numel(SessionNames);

    for session = 1:NumSessions

        Covariate{session} = ...
            double(Covariate{session});

        assert(all(isfinite(Covariate{session})), ...
            'Mean FD contains nonfinite values.');

        assert(all(Covariate{session} >= 0), ...
            'Mean FD contains negative values.');
    end


    %% 13.3. Assemble empirical evaluation sets

    NumOuter = numel(Splits.leftout);

    NumInner = numel(Splits.test{1});

    NumSets = NumOuter*(1+NumInner);

    EvaluationSets = cell(NumSets,1);

    EvaluationType = zeros(NumSets,1);

    Counter = 0;

    for no = 1:NumOuter

        Counter = Counter+1;

        EvaluationSets{Counter} = Splits.leftout{no};

        EvaluationType(Counter) = 1;

        for ni = 1:NumInner

            Counter = Counter+1;

            EvaluationSets{Counter} = ...
                Splits.test{no}{ni};

            EvaluationType(Counter) = 2;
        end
    end

    assert(Counter == NumSets, ...
        'Unexpected number of evaluation sets.');


    %% 13.4. Initialize empirical result arrays

    PredictionNames = { ...
        'Perfect', ...
        'Mean', ...
        'Noisy', ...
        'Shifted', ...
        'Scaled'};

    NumPredictions = numel(PredictionNames);

    % Dimensions:
    % Evaluation set x target x session x prediction.
    ResultSize = [NumSets,NumTargets, ...
        NumSessions,NumPredictions];

    R2NoInt = nan(ResultSize);

    R2WithInt = nan(ResultSize);

    R2Unadjusted = nan(ResultSize);

    ExactNoInt = 0;

    ExactWithInt = 0;

    EmpiricalNoIntError = 0;

    EmpiricalWithIntError = 0;

    EmpiricalSVDError = 0;

    EmpiricalSVDCount = 0;

    MinResidualRatio = [Inf,Inf];


    %% 13.5. Evaluate all empirical configurations

    for e = 1:NumSets

        Indices = EvaluationSets{e};

        for t = 1:NumTargets

            Actual = B(Indices,t);

            % Use identical constructed predictions
            % across both session-specific covariates.
            Predictions = { ...
                Actual, ...
                repmat(mean(Actual),numel(Actual),1), ...
                Actual+0.5*randn(size(Actual)), ...
                Actual+1, ...
                0.5*Actual};

            for session = 1:NumSessions

                C = Covariate{session}(Indices);

                % Characterize the amount of observed
                % variance remaining after adjustment.
                for m = 1:numel(Modes)

                    X = MakeDesign(C,Modes(m));

                    [~,Residual] = ...
                        y_regress_ss(Actual,X);

                    Ratio = norm( ...
                        Residual-mean(Residual)) / ...
                        norm(Actual-mean(Actual));

                    MinResidualRatio(m) = min( ...
                        MinResidualRatio(m),Ratio);
                end

                for p = 1:NumPredictions

                    Fit = Predictions{p};

                    % Historical no-intercept convention.
                    Expected = ...
                        GSPTB_ComputeR2_Covariate_Original( ...
                        Fit,Actual,C);

                    R2 = GSPTB_ComputeR2_Covariate( ...
                        Fit,Actual,C,false);

                    assert(isfinite(R2), ...
                        'Nonfinite empirical no-intercept R2.');

                    assert(isequal(R2,Expected), ...
                        'Empirical no-intercept mismatch.');

                    R2NoInt(e,t,session,p) = R2;

                    ExactNoInt = ExactNoInt+1;

                    EmpiricalNoIntError = max( ...
                        EmpiricalNoIntError,abs(R2-Expected));

                    % Historical intercept-inclusive convention.
                    Expected = ...
                        GSPTB_ComputeR2_Covariate_WithInt_Original( ...
                        Fit,Actual,C);

                    R2 = GSPTB_ComputeR2_Covariate( ...
                        Fit,Actual,C,true);

                    assert(isfinite(R2), ...
                        'Nonfinite empirical intercept R2.');

                    assert(isequal(R2,Expected), ...
                        'Empirical intercept mismatch.');

                    R2WithInt(e,t,session,p) = R2;

                    ExactWithInt = ExactWithInt+1;

                    EmpiricalWithIntError = max( ...
                        EmpiricalWithIntError,abs(R2-Expected));

                    % Retain unadjusted performance for
                    % subsequent sensitivity comparisons.
                    R2Unadjusted(e,t,session,p) = ...
                        GSPTB_ComputeR2(Fit,Actual);

                    % Independently validate noisy predictions
                    % using SVD projection under both modes.
                    if p == 3

                        for m = 1:numel(Modes)

                            X = MakeDesign(C,Modes(m));

                            Residuals = ResidualizeSVD( ...
                                [Fit,Actual],X);

                            Expected = GSPTB_ComputeR2( ...
                                Residuals(:,1),Residuals(:,2));

                            if Modes(m)

                                R2 = R2WithInt(e,t,session,p);

                            else

                                R2 = R2NoInt(e,t,session,p);
                            end

                            Error = abs(R2-Expected);

                            assert(Error < Tol, ...
                                'Empirical SVD mismatch.');

                            EmpiricalSVDError = max( ...
                                EmpiricalSVDError,Error);

                            EmpiricalSVDCount = ...
                                EmpiricalSVDCount+1;
                        end
                    end
                end
            end
        end
    end


    %% 13.6. Empirical reproducibility summary

    NumConfigurations = ...
        NumSets*NumTargets*NumSessions;

    NumComparisons = ...
        NumConfigurations*NumPredictions;

    assert(ExactNoInt == NumComparisons, ...
        'Incomplete no-intercept comparison coverage.');

    assert(ExactWithInt == NumComparisons, ...
        'Incomplete intercept comparison coverage.');

    fprintf('Participants: %d\n',NumSubjects);

    fprintf('Behavioral targets: %d\n',NumTargets);

    fprintf('Sessions: %d\n',NumSessions);

    fprintf('Outer evaluation sets: %d\n',NumOuter);

    fprintf('Inner evaluation sets: %d\n', ...
        NumOuter*NumInner);

    fprintf('Empirical configurations: %d\n', ...
        NumConfigurations);

    fprintf('Prediction configurations: %d\n', ...
        NumComparisons);

    fprintf('Exact no-intercept matches: %d/%d\n', ...
        ExactNoInt,NumComparisons);

    fprintf('Exact intercept matches: %d/%d\n', ...
        ExactWithInt,NumComparisons);

    fprintf('No-intercept maximum error: %.9g\n', ...
        EmpiricalNoIntError);

    fprintf('Intercept maximum error: %.9g\n', ...
        EmpiricalWithIntError);

    fprintf('Independent SVD comparisons: %d\n', ...
        EmpiricalSVDCount);

    fprintf('Independent SVD maximum error: %.9g\n', ...
        EmpiricalSVDError);

    fprintf('Minimum residual SD ratio (no intercept): %.9g\n', ...
        MinResidualRatio(1));

    fprintf('Minimum residual SD ratio (intercept): %.9g\n', ...
        MinResidualRatio(2));

    TestsPassed = TestsPassed+1;

    fprintf('Test 12: Empirical reproducibility -- PASS\n');



    %% 14. Test 13: Empirical intercept sensitivity


    %% 14.1. Compute signed performance differences

    Delta = R2WithInt-R2NoInt;

    DeltaNoIntRaw = R2NoInt-R2Unadjusted;

    DeltaWithIntRaw = R2WithInt-R2Unadjusted;

    assert(all(isfinite(Delta(:))), ...
        'Nonfinite intercept sensitivity values.');

    % Perfect predictions must remain perfect under
    % both residualization conventions.
    PerfectNoInt = R2NoInt(:,:,:,1);

    PerfectWithInt = R2WithInt(:,:,:,1);

    assert(all(PerfectNoInt(:) == 1), ...
        'Empirical perfect no-intercept prediction failed.');

    assert(all(PerfectWithInt(:) == 1), ...
        'Empirical perfect intercept prediction failed.');

    % A constant prediction offset must be removed
    % by intercept-inclusive residualization.
    ShiftedWithInt = R2WithInt(:,:,:,4);

    ShiftedPredictionError = max( ...
        abs(ShiftedWithInt(:)-1));

    assert(ShiftedPredictionError < Tol, ...
        'Empirical prediction offset invariance failed.');

    % Mean predictions must yield R2 = 0 after
    % intercept-inclusive residualization.
    MeanWithInt = R2WithInt(:,:,:,2);

    MeanPredictionError = max(abs(MeanWithInt(:)));

    assert(MeanPredictionError < Tol, ...
        'Empirical mean prediction identity failed.');

    % Scaling predictions by 0.5 must yield R2 = 0.75
    % under intercept-inclusive residualization.
    ScaledWithInt = R2WithInt(:,:,:,5);

    ScaledPredictionError = max( ...
        abs(ScaledWithInt(:)-0.75));

    assert(ScaledPredictionError < Tol, ...
        'Empirical scaled prediction identity failed.');


    %% 14.2. Global sensitivity summary

    fprintf('\nEmpirical intercept sensitivity:\n');

    fprintf('Delta = R2 with intercept - R2 without intercept\n');

    PrintDeltaSummary('All prediction types',Delta);

    PrintDeltaSummary('Noisy predictions',Delta(:,:,:,3));

    % Compare both adjusted metrics with unadjusted R2.
    fprintf('\nAdjustment relative to unadjusted R2:\n');

    PrintDeltaSummary('No intercept',DeltaNoIntRaw);

    PrintDeltaSummary('With intercept',DeltaWithIntRaw);


    %% 14.3. Sensitivity by prediction type

    fprintf('\nSensitivity by prediction type:\n');

    for p = 1:NumPredictions

        PrintDeltaSummary( ...
            PredictionNames{p},Delta(:,:,:,p));
    end


    %% 14.4. Sensitivity by behavioral target

    % Focus on noisy predictions to avoid pooling
    % qualitatively distinct analytical prediction cases.
    fprintf('\nNoisy prediction sensitivity by target:\n');

    for t = 1:NumTargets

        PrintDeltaSummary( ...
            TargetNames{t},Delta(:,t,:,3));
    end


    %% 14.5. Sensitivity by session

    fprintf('\nNoisy prediction sensitivity by session:\n');

    for session = 1:NumSessions

        PrintDeltaSummary( ...
            SessionNames{session},Delta(:,:,session,3));
    end


    %% 14.6. Sensitivity by evaluation set type

    fprintf('\nNoisy prediction sensitivity by set type:\n');

    PrintDeltaSummary('Outer test sets', ...
        Delta(EvaluationType == 1,:,:,3));

    PrintDeltaSummary('Inner validation sets', ...
        Delta(EvaluationType == 2,:,:,3));


    %% 14.7. Target-by-session sensitivity

    fprintf('\nNoisy prediction sensitivity by target/session:\n');

    for t = 1:NumTargets

        for session = 1:NumSessions

            Name = sprintf('%s / %s', ...
                TargetNames{t},SessionNames{session});

            PrintDeltaSummary( ...
                Name,Delta(:,t,session,3));
        end
    end


    %% 14.8. Analytical empirical identities

    fprintf('\nEmpirical analytical identities:\n');

    fprintf('Shifted prediction maximum error: %.9g\n', ...
        ShiftedPredictionError);

    fprintf('Mean prediction maximum error: %.9g\n', ...
        MeanPredictionError);

    fprintf('Scaled prediction maximum error: %.9g\n', ...
        ScaledPredictionError);

    TestsPassed = TestsPassed+1;

    fprintf('Test 13: Empirical sensitivity -- PASS\n');

else

    NumTests = NumTests-2;

    fprintf('Test 12: Empirical reproducibility -- SKIPPED\n');

    fprintf('Test 13: Empirical sensitivity -- SKIPPED\n');
end



%% 15. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Synthetic no-intercept comparisons: %d\n', ...
    SyntheticNoIntCount);

fprintf('Synthetic no-intercept maximum error: %.9g\n', ...
    SyntheticNoIntError);

fprintf('Synthetic intercept comparisons: %d\n', ...
    SyntheticWithIntCount);

fprintf('Synthetic intercept maximum error: %.9g\n', ...
    SyntheticWithIntError);

fprintf('Synthetic SVD configurations: %d\n', ...
    SVDConfigurations);

fprintf('Synthetic SVD maximum error: %.9g\n', ...
    SVDMaxError);

fprintf('Residual orthogonality maximum error: %.9g\n', ...
    OrthogonalityMaxError);

fprintf('Residual QR/SVD maximum error: %.9g\n', ...
    ResidualSVDMaxError);

fprintf('Intercept residual mean maximum error: %.9g\n', ...
    ResidualMeanMaxError);

fprintf('Offset invariance maximum error: %.9g\n', ...
    OffsetInvarianceError);

fprintf('No-intercept offset difference: %.9g\n', ...
    NoIntOffsetDifference);

fprintf('Centered covariate maximum error: %.9g\n', ...
    CenteredCovariateError);

fprintf('Centered covariate identity error: %.9g\n', ...
    CenteredIdentityError);

fprintf('No-intercept centering difference: %.9g\n', ...
    NoIntCenteringDifference);

fprintf('Rank-deficient design configurations: %d\n', ...
    RankConfigurations);

fprintf('Rank-deficient design maximum error: %.9g\n', ...
    RankDeficientMaxError);

fprintf('Residual variance diagnostics: %d\n', ...
    NumDiagnosticConfigurations);

fprintf('Orientation configurations: %d\n', ...
    OrientationConfigurations);

fprintf('Precision configurations: %d\n', ...
    PrecisionConfigurations);

fprintf('Precision convention maximum error: %.9g\n', ...
    PrecisionMaxError);

fprintf('Invalid configurations rejected: %d\n', ...
    NumInvalid);

fprintf('Tests passed: %d/%d\n',TestsPassed,NumTests);

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



function X = MakeDesign(C,IncludeIntercept)
% MakeDesign - Construct a covariate design matrix.
%
% Inputs:
%   C                - N-by-P covariate matrix.
%   IncludeIntercept - Logical intercept inclusion flag.
%
% Outputs:
%   X                - Covariate design matrix.

    X = double(C);

    if IncludeIntercept

        X = [ones(size(X,1),1),X];
    end
end



function Residuals = ResidualizeSVD(Y,X)
% ResidualizeSVD - Independently residualize observations
% using the column space of a covariate design matrix.
%
% Inputs:
%   Y - N-by-M observation matrix.
%   X - N-by-P covariate design matrix.
%
% Outputs:
%   Residuals - N-by-M residual matrix.
%
% Notes:
%   Uses an SVD-based orthogonal projection with
%   conventional numerical rank determination.
%   Zero-rank design matrices leave Y unchanged.

    [U,S,~] = svd(X,'econ');

    SingularValues = diag(S);

    if isempty(SingularValues)

        Residuals = Y;

        return;
    end

    % Determine the numerical rank of the design.
    RankTolerance = max(size(X))* ...
        eps(max(SingularValues));

    RankX = sum(SingularValues > RankTolerance);

    if RankX == 0

        Residuals = Y;

        return;
    end

    % Project onto the orthogonal complement of the
    % covariate design column space.
    Q = U(:,1:RankX);

    Residuals = Y-Q*(Q'*Y);
end



function R2 = HistoricalR2(Fit,Actual,C,IncludeIntercept)
% HistoricalR2 - Evaluate the corresponding historical
% covariate-adjusted R2 implementation.

    if IncludeIntercept

        R2 = GSPTB_ComputeR2_Covariate_WithInt_Original( ...
            Fit,Actual,C);

    else

        R2 = GSPTB_ComputeR2_Covariate_Original( ...
            Fit,Actual,C);
    end
end



function PrintDeltaSummary(Name,Values)
% PrintDeltaSummary - Print descriptive statistics for
% signed differences between performance metrics.
%
% Inputs:
%   Name   - Description of the evaluated configuration.
%   Values - Array of signed performance differences.
%
% Notes:
%   All entries are pooled descriptively. No statistical
%   independence between configurations is assumed.

    Values = Values(:);

    Quartiles = prctile(Values,[25,50,75]);

    fprintf(['%-28s N=%5d | Median=% .6g | ' ...
        'IQR=[% .6g,% .6g] | MaxAbs=%.6g\n'], ...
        Name,numel(Values),Quartiles(2), ...
        Quartiles(1),Quartiles(3),max(abs(Values)));
end



function MustFail(Fun)
% MustFail - Verify that an invalid function call
% raises an error.

    Failed = false;

    try

        Fun();

    catch

        Failed = true;
    end

    assert(Failed,'An invalid configuration was accepted.');
end