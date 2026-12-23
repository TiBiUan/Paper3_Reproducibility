% Validate_ComputeJointRegionalFeatures - Validate joint
% regional and interregional functional feature computation.
%
% Description:
%   Validates GSPTB_ComputeJointRegionalFeatures using
%   synthetic functional time courses and representative
%   empirical graph spectrally filtered HCP acquisitions.
%
%   The validation assesses logarithmic structural
%   decoupling index computation, ordered cross-frequency
%   second moments, invalid-energy conventions, selective
%   feature computation, reuse of regional energies,
%   numerical precision and exact numerical reproducibility.
%
% Configuration:
%   Root         - Path to the Paper 3 Inputs directory.
%
%   RunEmpirical - Logical flag indicating whether empirical
%                  validation should be performed.
%                  Default: true.
%
% Validation tests:
%   Test 1  - Logarithmic structural decoupling index.
%   Test 2  - Cross-frequency second moments.
%   Test 3  - Signal ordering and matrix asymmetry.
%   Test 4  - Temporal offsets and amplitude scaling.
%   Test 5  - Invalid regional energies and SDI policies.
%   Test 6  - Identical signals and single-region signals.
%   Test 7  - Selective feature computation.
%   Test 8  - Reuse of previously computed energies.
%   Test 9  - Numerical precision conventions.
%   Test 10 - Rejection of invalid inputs.
%   Test 11 - Original implementation agreement.
%   Test 12 - Empirical validation using HCP data.
%
% Notes:
%   - Synthetic data are generated using a fixed random seed.
%   - Mathematical comparisons use a tolerance of 1e-10
%     to accommodate double-precision numerical roundoff.
%   - Original implementation comparisons require exact
%     numerical agreement, including matching NaN patterns.
%   - Direct regional cross-frequency computation is
%     compared with matrix-based diagonal extraction
%     within numerical tolerance.
%   - Empirical validation uses ten evenly spaced participant
%     positions, both resting-state sessions and representative
%     spectral cutoffs.
%   - Empirical reconstruction preserves the original
%     single-precision Fourier coefficient caching convention.
%   - The terminal cutoff is excluded from empirical
%     validation, following the original Layer 7 convention.
%   - Feature vectorization, storage precision, kernel
%     construction and behavioral prediction are not assessed.
%
% Dependencies:
%   GSPTB_ComputeJointRegionalFeatures
%   GSPTB_ComputeJointRegionalFeatures_Original
%   GSPTB_ComputeRegionalFeatures
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics



%% 0. Initialization

clear;

clc;

% Ensure reproducibility of synthetic data.
rng(42,'twister');

% Path to the empirical input data.
Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

% Enable or disable empirical validation.
RunEmpirical = true;

% Record the total validation time.
Timer = tic;

% Synthetic data configuration.
R = 12;

T = 80;

% Generate two signals with distinct temporal means.
XLow = randn(T,R)+linspace(-2,2,R);

XHigh = randn(T,R)+linspace(1,-1,R);

% Numerical tolerance for mathematical comparisons.
Tol = 1e-10;



%% 1. Logarithmic structural decoupling index

[SDI,RC,Cross] = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh);

% Independently compute the logarithm of the ratio
% between regional Euclidean norms.
Expected = log(vecnorm(XHigh,2,1)./ ...
    vecnorm(XLow,2,1));

Check(SDI,Expected,Tol);

SDIIdentityError = max(abs(SDI-Expected));

% Multiplying the high-frequency signal by a positive
% constant must shift LogSDI by the logarithm of that
% constant.
Scale = 3;

SDIScaled = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,Scale*XHigh);

Check(SDIScaled,SDI+log(Scale),Tol);

fprintf('Test 1: LogSDI -- PASS\n');



%% 2. Cross-frequency second moments

% Independently compute cross-frequency second moments
% using explicit regional pairings.
Expected = zeros(R);

for i = 1:R

    for j = 1:R

        Expected(i,j) = ...
            sum(XLow(:,i).*XHigh(:,j))/T;
    end
end

Check(Cross,Expected,Tol);

CrossIdentityError = max(abs(Cross(:)-Expected(:)));

% Regional cross-frequency second moments must equal
% the diagonal of the full matrix exactly.
assert(isequal(RC,diag(Cross)'), ...
    'Regional cross-frequency diagonal mismatch.');

% Independently compute the regional second moments.
ExpectedRegional = mean(XLow.*XHigh,1);

Check(RC,ExpectedRegional,Tol);

fprintf('Test 2: Cross-frequency second moments -- PASS\n');



%% 3. Signal ordering and matrix asymmetry

% Swapping the two filtered signals must reverse
% the sign of LogSDI and transpose the cross matrix.
[SDISwap,RCSwap,CrossSwap] = ...
    GSPTB_ComputeJointRegionalFeatures(XHigh,XLow);

Check(SDISwap,-SDI,Tol);

Check(RCSwap,RC,Tol);

Check(CrossSwap,Cross',Tol);

% The synthetic cross-frequency matrix must contain
% distinct entries in its two off-diagonal triangles.
assert(norm(Cross-Cross','fro') > Tol, ...
    'Synthetic cross-frequency matrix is symmetric.');

fprintf('Test 3: Signal ordering and asymmetry -- PASS\n');



%% 4. Temporal offsets and amplitude scaling

% Introduce distinct temporal offsets in both signals.
OffsetLow = linspace(1,2,R);

OffsetHigh = linspace(-2,1,R);

ZLow = XLow+OffsetLow;

ZHigh = XHigh+OffsetHigh;

[~,RCO,CrossO] = GSPTB_ComputeJointRegionalFeatures( ...
    ZLow,ZHigh);

% Uncentered cross-frequency second moments must
% preserve the contributions of the temporal means.
Expected = Cross+ ...
    mean(XLow,1)'*OffsetHigh+ ...
    OffsetLow'*mean(XHigh,1)+ ...
    OffsetLow'*OffsetHigh;

Check(CrossO,Expected,Tol);

Check(RCO,diag(Expected)',Tol);

% Verify amplitude scaling of all three representations.
ScaleLow = linspace(0.5,2,R);

ScaleHigh = linspace(2,0.5,R);

[SDIS,RCS,CrossS] = GSPTB_ComputeJointRegionalFeatures( ...
    XLow.*ScaleLow,XHigh.*ScaleHigh);

Check(SDIS,SDI+log(ScaleHigh./ScaleLow),Tol);

Check(CrossS,Cross.*(ScaleLow'*ScaleHigh),Tol);

Check(RCS,RC.*ScaleLow.*ScaleHigh,Tol);

fprintf('Test 4: Temporal offsets and scaling -- PASS\n');



%% 5. Invalid regional energies and SDI policies

% Introduce a zero-energy region in each signal.
ZLow = XLow;

ZHigh = XHigh;

ZLow(:,1) = 0;

ZHigh(:,2) = 0;

% The default policy must invalidate the entire vector.
[SDIZ,RCZ,CrossZ] = GSPTB_ComputeJointRegionalFeatures( ...
    ZLow,ZHigh);

assert(all(isnan(SDIZ)), ...
    'Default invalid-SDI convention was not preserved.');

% Invalid LogSDI must not prevent computation of the
% cross-frequency representations.
assert(all(isfinite(RCZ)) && ...
    all(isfinite(CrossZ(:))), ...
    'Invalid LogSDI affected cross-frequency computation.');

assert(all(CrossZ(1,:) == 0), ...
    'Zero low-frequency signal produced nonzero row.');

assert(all(CrossZ(:,2) == 0), ...
    'Zero high-frequency signal produced nonzero column.');

% The regional policy must invalidate only affected
% regions and preserve the remaining LogSDI values.
Opts = struct();

Opts.InvalidSDIPolicy = 'regional';

[SDIR,RCR,CrossR] = GSPTB_ComputeJointRegionalFeatures( ...
    ZLow,ZHigh,Opts);

assert(isequal(isnan(SDIR),[true,true,false(1,R-2)]), ...
    'Incorrect regional invalid-SDI pattern.');

Check(SDIR(3:end),SDI(3:end),Tol);

assert(isequal(RCR,RCZ) && isequal(CrossR,CrossZ), ...
    'Invalid-SDI policy affected cross-frequency features.');

% A completely zero signal must produce an entirely
% invalid LogSDI vector under either policy.
for Policy = {'all','regional'}

    Opts.InvalidSDIPolicy = Policy{1};

    [SDIZ,RCZ,CrossZ] = ...
        GSPTB_ComputeJointRegionalFeatures( ...
            zeros(T,R),XHigh,Opts);

    assert(all(isnan(SDIZ)), ...
        'Zero-energy signal produced valid LogSDI.');

    assert(isequal(RCZ,zeros(1,R)) && ...
        isequal(CrossZ,zeros(R)), ...
        'Zero signal produced nonzero cross moments.');
end

% Strictly positive energies must remain valid even
% when they are much smaller than machine epsilon.
ZLow = 1e-20*XLow;

ZHigh = 1e-20*XHigh;

SDIZ = GSPTB_ComputeJointRegionalFeatures(ZLow,ZHigh);

Check(SDIZ,SDI,Tol);

fprintf('Test 5: Invalid energies and SDI policies -- PASS\n');



%% 6. Identical signals and single-region signals

% Identical nonzero signals must have zero LogSDI.
[SDIS,RCS,CrossS] = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XLow);

assert(isequal(SDIS,zeros(1,R)), ...
    'Identical signals produced nonzero LogSDI.');

Check(CrossS,CrossS',Tol);

Check(RCS,mean(XLow.^2,1),Tol);

% For identical signals, the cross-frequency matrix
% equals the uncentered second-moment matrix.
Expected = (XLow'*XLow)/T;

Check(CrossS,Expected,Tol);

% Verify feature values and dimensions for one region.
ZLow = [1;2;3;4;5];

ZHigh = 2*ZLow;

[SDIS,RCS,CrossS] = GSPTB_ComputeJointRegionalFeatures( ...
    ZLow,ZHigh);

Check(SDIS,log(2),Tol);

Check(RCS,22,Tol);

Check(CrossS,22,Tol);

% Constant nonzero signals have well-defined LogSDI
% and cross-frequency second moments.
[SDIS,RCS,CrossS] = GSPTB_ComputeJointRegionalFeatures( ...
    2*ones(T,1),3*ones(T,1));

Check(SDIS,log(3/2),Tol);

Check(RCS,6,Tol);

Check(CrossS,6,Tol);

fprintf('Test 6: Identical and single-region signals -- PASS\n');



%% 7. Selective feature computation

% Evaluate all seven nonempty subsets of the three
% supported feature representations.
Names = {'logsdi','regionalcross','cross'};

Expected = {SDI,RC,Cross};

NumSelective = 0;

MaxSelectiveCrossError = 0;

for Mask = 1:7

    Requested = logical(bitget(Mask,1:3));

    Opts = struct();

    Opts.FeatureNames = Names(Requested);

    Outputs = cell(1,3);

    [Outputs{:}] = GSPTB_ComputeJointRegionalFeatures( ...
        XLow,XHigh,Opts);

    for f = 1:3

        if Requested(f)

            if f == 2 && ~Requested(3)

                % Direct regional computation is equivalent
                % to matrix-based diagonal extraction.
                Check(Outputs{f},Expected{f},Tol);

                d = max(abs(Outputs{f}-Expected{f}));

                MaxSelectiveCrossError = max( ...
                    MaxSelectiveCrossError,d);

            else

                assert(isequaln(Outputs{f},Expected{f}), ...
                    'Selective feature computation mismatch.');
            end

        else

            assert(isempty(Outputs{f}), ...
                'Unrequested feature was computed.');
        end
    end

    NumSelective = NumSelective+1;
end

% Verify case-insensitive feature names and duplicates.
Opts = struct();

Opts.FeatureNames = ["LOGSDI","logsdi"];

[SDIS,RCS,CrossS] = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts);

assert(isequal(SDIS,SDI) && ...
    isempty(RCS) && isempty(CrossS), ...
    'Feature name normalization failed.');

fprintf('Test 7: Selective feature computation -- PASS\n');



%% 8. Reuse of previously computed energies

% Compute regional energies using the previously
% validated regional feature implementation.
[~,~,~,ELow] = GSPTB_ComputeRegionalFeatures( ...
    XLow,{'energy'});

[~,~,~,EHigh] = GSPTB_ComputeRegionalFeatures( ...
    XHigh,{'energy'});

Opts = struct();

Opts.ELow = ELow;

Opts.EHigh = EHigh;

[SDIS,RCS,CrossS] = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts);

assert(isequal(SDIS,SDI) && ...
    isequal(RCS,RC) && isequal(CrossS,Cross), ...
    'Supplied regional energies changed feature values.');

% Column energy vectors must produce identical results.
Opts.ELow = ELow';

Opts.EHigh = EHigh';

SDIS = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts);

assert(isequal(SDIS,SDI), ...
    'Energy vector orientation mismatch.');

% Verify consistency for single-precision supplied energies.
Opts.ELow = single(ELow);

Opts.EHigh = single(EHigh);

SDIS = GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts);

ExpectedSDI = 0.5*( ...
    log(double(Opts.EHigh))-log(double(Opts.ELow)));

assert(isequal(SDIS,ExpectedSDI), ...
    'Supplied energy precision convention mismatch.');

% Verify energy reuse when some regions are invalid.
ZLow = XLow;

ZLow(:,1) = 0;

Opts.ELow = mean(ZLow.^2,1);

Opts.EHigh = EHigh;

for Policy = {'all','regional'}

    Opts.InvalidSDIPolicy = Policy{1};

    RefOpts = struct();

    RefOpts.InvalidSDIPolicy = Policy{1};

    A = GSPTB_ComputeJointRegionalFeatures( ...
        ZLow,XHigh,Opts);

    B = GSPTB_ComputeJointRegionalFeatures( ...
        ZLow,XHigh,RefOpts);

    assert(isequaln(A,B), ...
        'Energy reuse changed invalid-SDI handling.');
end

fprintf('Test 8: Reuse of regional energies -- PASS\n');



%% 9. Numerical precision conventions

% Consider all four combinations of single- and
% double-precision input signals.
NumPrecision = 0;

MaxPrecisionError = 0;

for Mode = 1:4

    ZLow = XLow;

    ZHigh = XHigh;

    if Mode == 2 || Mode == 3

        ZLow = single(ZLow);
    end

    if Mode == 2 || Mode == 4

        ZHigh = single(ZHigh);
    end

    [A,B,C] = GSPTB_ComputeJointRegionalFeatures( ...
        ZLow,ZHigh);

    [AR,BR,CR] = ...
        GSPTB_ComputeJointRegionalFeatures_Original( ...
            double(ZLow),double(ZHigh));

    assert(isa(A,'double') && isa(B,'double') && ...
        isa(C,'double'), ...
        'Incorrect output precision.');

    assert(isequaln(A,AR) && isequal(B,BR) && ...
        isequal(C,CR), ...
        'Numerical precision convention mismatch.');

    d = max([max(abs(A(:)-AR(:))), ...
        max(abs(B(:)-BR(:))), ...
        max(abs(C(:)-CR(:)))]);

    MaxPrecisionError = max(MaxPrecisionError,d);

    NumPrecision = NumPrecision+1;
end

fprintf('Test 9: Numerical precision -- PASS\n');



%% 10. Rejection of invalid inputs

% Inconsistent temporal dimensions.
MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh(1:end-1,:)), ...
    'Filtered signals must have identical dimensions');

% Inconsistent regional dimensions.
MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh(:,1:end-1)), ...
    'Filtered signals must have identical dimensions');

% Insufficient number of time points.
MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow(1:2,:),XHigh(1:2,:)), ...
    'At least three time points');

% Empty signals.
MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    zeros(T,0),zeros(T,0)),'');

% Nonfinite signal values.
Z = XLow;

Z(1,1) = NaN;

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    Z,XHigh),'');

Z(1,1) = Inf;

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    Z,XHigh),'');

% Complex signals.
MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh+1i),'');

% Invalid configuration type.
MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,123),'Opts must');

% Unsupported configuration field.
Opts = struct();

Opts.Unknown = true;

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'Unsupported configuration field');

% Unsupported feature name.
Opts = struct();

Opts.FeatureNames = {'unknown'};

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'Unsupported feature name');

% Empty feature selection.
Opts.FeatureNames = {};

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'FeatureNames must');

% Unsupported invalid-SDI policy.
Opts = struct();

Opts.InvalidSDIPolicy = 'pseudocount';

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'Unsupported invalid-SDI policy');

% Only one supplied energy vector.
Opts = struct();

Opts.ELow = ones(1,R);

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'Both regional energy vectors');

% Incorrect number of supplied regional energies.
Opts.EHigh = ones(1,R-1);

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'');

% Negative regional energy.
Opts.EHigh = ones(1,R);

Opts.EHigh(1) = -1;

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'');

% Nonfinite regional energy.
Opts.EHigh(1) = NaN;

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'');

Opts.EHigh(1) = Inf;

MustFail(@() GSPTB_ComputeJointRegionalFeatures( ...
    XLow,XHigh,Opts),'');

fprintf('Test 10: Invalid inputs -- PASS\n');



%% 11. Original implementation agreement

% Construct signals with partially invalid energies.
ZLow = XLow;

ZHigh = XHigh;

ZLow(:,1) = 0;

ZHigh(:,2) = 0;

% Representative synthetic signal pairings.
Signals = { ...
    XLow,XHigh; ...
    XHigh,XLow; ...
    XLow,XLow; ...
    XLow-mean(XLow,1),XHigh-mean(XHigh,1); ...
    XLow+3,XHigh-2; ...
    ZLow,XHigh; ...
    XLow,ZHigh; ...
    ZLow,ZHigh; ...
    zeros(T,R),XHigh; ...
    XLow,zeros(T,R); ...
    ones(T,R),2*ones(T,R); ...
    XLow(:,1),XHigh(:,1); ...
    double(single(XLow)),double(single(XHigh))};

NumSynthetic = size(Signals,1);

SyntheticResults = zeros(NumSynthetic,3);

NumSyntheticInvalidSDI = 0;

% Compare all three representations with the original
% implementation, including invalid LogSDI vectors.
for n = 1:NumSynthetic

    [SyntheticResults(n,:),InvalidSDI] = Compare( ...
        Signals{n,1},Signals{n,2});

    NumSyntheticInvalidSDI = ...
        NumSyntheticInvalidSDI+InvalidSDI;
end

fprintf('Test 11: Original implementation agreement -- PASS\n');

fprintf('Synthetic feature configurations: %d\n', ...
    NumSynthetic);

fprintf('Synthetic invalid-SDI configurations: %d\n', ...
    NumSyntheticInvalidSDI);

fprintf('Selective feature configurations: %d\n', ...
    NumSelective);

fprintf('Synthetic selective cross max error: %.9g\n', ...
    MaxSelectiveCrossError);

fprintf('Synthetic precision configurations: %d\n', ...
    NumPrecision);

fprintf('Precision convention max error: %.9g\n', ...
    MaxPrecisionError);

fprintf('Synthetic original max LogSDI error: %.9g\n', ...
    max(SyntheticResults(:,1)));

fprintf('Synthetic original max regional cross error: %.9g\n', ...
    max(SyntheticResults(:,2)));

fprintf('Synthetic original max cross matrix error: %.9g\n', ...
    max(SyntheticResults(:,3)));



%% 12. Empirical validation

if RunEmpirical


    %% 12.1. Data loading and configuration

    Cfg = GSPTB_Paper3Config();

    % Select ten approximately evenly spaced participant
    % positions from the complete HCP cohort.
    Cfg.Data.ToLoad = round(linspace(1,875,10));

    % Initialize the reference atlas configuration.
    [~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Load functional and structural data.
    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

    R = Data.NumRegions;

    Threshold = Cfg.Data.ScrubbingThreshold;

    % Representative spectral cutoffs.
    KValues = unique([1,5, ...
        round(R*[0.1,0.25,0.5,0.75,0.9]),R]);

    % Preserve the original Layer 7 convention excluding
    % joint feature computation at the terminal cutoff.
    KValues = KValues(KValues < R);

    % Each participant-session-cutoff configuration
    % yields one set of joint feature representations.
    N = Data.NumSubjects*numel(Cfg.Tasks.Names)* ...
        numel(KValues);

    % Store maximum absolute differences:
    %
    %   Column 1: LogSDI.
    %   Column 2: Regional cross-frequency moments.
    %   Column 3: Full cross-frequency matrix.
    Results = zeros(N,3);

    SelectiveCrossResults = zeros(N,1);

    InvalidSDIResults = false(N,1);

    EnergyReuseMatches = false(N,1);

    Row = 0;


    %% 12.2. Construction of rectangular spectral filters

    Filters = cell(numel(KValues),2);

    for k = 1:numel(KValues)

        K = KValues(k);

        % Low-frequency spectral support.
        hL = zeros(R,1);

        hL(1:K) = 1;

        % High-frequency spectral support.
        hH = zeros(R,1);

        hH(end-K+1:end) = 1;

        Filters(k,:) = {hL,hH};
    end


    %% 12.3. Participant-wise validation

    for s = 1:Data.NumSubjects

        SubjectTimer = tic;

        % Compute the participant-specific normalized
        % Laplacian and ordered harmonic basis.
        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        [U,~] = GSPTB_ComputeSortedHarmonics(L);

        % Repeat validation for both resting-state sessions.
        for session = 1:numel(Cfg.Tasks.Names)

            Name = ['X_',Cfg.Tasks.Names{session}];

            X = Data.(Name){s};

            FD = Data.FramewiseDisplacement( ...
                :,s,(session-1)*2+(1:2));

            % Compute the graph Fourier coefficients.
            XHat = GSPTB_ComputeGraphFourierCoefficients( ...
                U,X,FD,Threshold);

            % Preserve the original single-precision
            % spectral caching convention.
            XHatCache = single(XHat);

            % Evaluate all representative spectral cutoffs.
            for k = 1:numel(KValues)

                % Reconstruct both filtered signals.
                XLow = GSPTB_ReconstructFilteredSignal( ...
                    U,XHatCache,Filters{k,1});

                XHigh = GSPTB_ReconstructFilteredSignal( ...
                    U,XHatCache,Filters{k,2});

                Row = Row+1;

                % Compare all original joint representations.
                [Results(Row,:),InvalidSDIResults(Row)] = ...
                    Compare(XLow,XHigh);

                % Compute all joint representations.
                [SDI,RC,Cross] = ...
                    GSPTB_ComputeJointRegionalFeatures( ...
                        XLow,XHigh);

                % Evaluate direct regional cross-frequency
                % computation independently.
                Opts = struct();

                Opts.FeatureNames = {'regionalcross'};

                [~,RCOnly,~] = ...
                    GSPTB_ComputeJointRegionalFeatures( ...
                        XLow,XHigh,Opts);

                d = max(abs(RCOnly-RC));

                CrossScale = max(1,max(abs(RC)));

                assert(d <= Tol*CrossScale, ...
                    'Selective cross-frequency tolerance exceeded.');

                SelectiveCrossResults(Row) = d;

                % Reuse previously computed regional energies,
                % as intended for the migrated Layer 7 script.
                [~,~,~,ELow] = ...
                    GSPTB_ComputeRegionalFeatures( ...
                        XLow,{'energy'});

                [~,~,~,EHigh] = ...
                    GSPTB_ComputeRegionalFeatures( ...
                        XHigh,{'energy'});

                Opts = struct();

                Opts.ELow = ELow;

                Opts.EHigh = EHigh;

                [SDIR,RCR,CrossR] = ...
                    GSPTB_ComputeJointRegionalFeatures( ...
                        XLow,XHigh,Opts);

                EnergyReuseMatches(Row) = ...
                    isequaln(SDIR,SDI) && ...
                    isequal(RCR,RC) && ...
                    isequal(CrossR,Cross);

                assert(EnergyReuseMatches(Row), ...
                    'Supplied regional energy mismatch.');
            end
        end

        fprintf(['Participant %d/%d (HCP %d): ' ...
            '%.2f seconds -- PASS\n'], ...
            s,Data.NumSubjects,Data.SubjectIndices(s), ...
            toc(SubjectTimer));
    end


    %% 12.4. Empirical validation summary

    assert(Row == N, ...
        'Unexpected number of empirical configurations.');

    fprintf('\nEmpirical validation summary:\n');

    fprintf('Empirical configurations: %d\n',Row);

    fprintf('Empirical invalid-SDI configurations: %d\n', ...
        sum(InvalidSDIResults));

    fprintf('Exact original LogSDI matches: %d/%d\n', ...
        sum(Results(:,1) == 0),Row);

    fprintf('Exact original regional cross matches: %d/%d\n', ...
        sum(Results(:,2) == 0),Row);

    fprintf('Exact original cross matrix matches: %d/%d\n', ...
        sum(Results(:,3) == 0),Row);

    fprintf('Exact supplied-energy matches: %d/%d\n', ...
        sum(EnergyReuseMatches),Row);

    fprintf('Empirical original max LogSDI error: %.9g\n', ...
        max(Results(:,1)));

    fprintf('Empirical original max regional cross error: %.9g\n', ...
        max(Results(:,2)));

    fprintf('Empirical original max cross matrix error: %.9g\n', ...
        max(Results(:,3)));

    fprintf('Empirical selective cross max error: %.9g\n', ...
        max(SelectiveCrossResults));

    fprintf(['Empirical selective cross median ' ...
        'of maxima: %.9g\n'],median(SelectiveCrossResults));

    fprintf('Test 12: Empirical validation -- PASS\n');
end



%% 13. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('LogSDI identity max error: %.9g\n', ...
    SDIIdentityError);

fprintf('Cross-frequency identity max error: %.9g\n', ...
    CrossIdentityError);

if RunEmpirical

    fprintf('Tests passed: 12/12\n');

else

    fprintf('Synthetic tests passed: 11/11\n');

    fprintf('Empirical validation was not performed.\n');
end

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



%% Local functions

function [d,InvalidSDI] = Compare(XLow,XHigh)
% Compare - Compare joint regional features with the
% original implementation.
%
% Inputs:
%   XLow  - Double-precision low-frequency time courses.
%
%   XHigh - Double-precision high-frequency time courses.
%
% Outputs:
%   d          - 1-by-3 vector containing the maximum
%                absolute differences for LogSDI, regional
%                cross-frequency moments and the full
%                cross-frequency matrix.
%
%   InvalidSDI - Logical scalar indicating an invalid
%                LogSDI configuration.
%
% Notes:
%   Exact numerical agreement is required for all three
%   feature representations, including NaN patterns.
%   Matching entirely invalid LogSDI vectors are assigned
%   a comparison error of zero.



    %% 1. Feature computation

    [A,B,C] = GSPTB_ComputeJointRegionalFeatures( ...
        XLow,XHigh);

    [AR,BR,CR] = ...
        GSPTB_ComputeJointRegionalFeatures_Original( ...
            XLow,XHigh);



    %% 2. Exact numerical comparison

    assert(isequaln(A,AR), ...
        'Original LogSDI mismatch.');

    assert(isequal(B,BR), ...
        'Original regional cross-frequency mismatch.');

    assert(isequal(C,CR), ...
        'Original cross-frequency matrix mismatch.');

    assert(all(isfinite(B(:))) && ...
        all(isfinite(C(:))), ...
        'Nonfinite cross-frequency representations.');



    %% 3. Maximum absolute differences

    InvalidSDI = any(isnan(A));

    if InvalidSDI

        % Under the original policy, an invalid LogSDI
        % configuration must contain only NaN values.
        assert(all(isnan(A)) && all(isnan(AR)), ...
            'Incorrect original invalid-SDI convention.');

        dSDI = 0;

    else

        assert(all(isfinite(A)) && all(isfinite(AR)), ...
            'Nonfinite valid LogSDI values.');

        dSDI = max(abs(A(:)-AR(:)));
    end

    d = [dSDI, ...
         max(abs(B(:)-BR(:))), ...
         max(abs(C(:)-CR(:)))];
end



function Check(A,B,Tol)
% Check - Verify numerical agreement between matrices.
%
% Inputs:
%   A   - First numerical matrix.
%
%   B   - Second numerical matrix.
%
%   Tol - Absolute numerical tolerance.

    % Verify dimensional consistency.
    assert(isequal(size(A),size(B)), ...
        'Matrix dimensions differ.');

    % Verify that both matrices contain finite values.
    assert(all(isfinite(A(:))) && all(isfinite(B(:))), ...
        'Nonfinite matrix values.');

    % Verify agreement within the numerical tolerance.
    assert(max(abs(A(:)-B(:))) <= Tol, ...
        'Numerical tolerance exceeded.');
end



function MustFail(f,Message)
% MustFail - Verify rejection of an invalid request.
%
% Inputs:
%   f       - Function handle corresponding to an
%             invalid computational request.
%
%   Message - Expected diagnostic substring.
%             An empty string permits any error message.

    try

        f();

    catch ME

        % Verify the expected diagnostic, when supplied.
        assert(isempty(Message) || ...
            contains(ME.message,Message),ME.message);

        return
    end

    % The invalid request must not complete successfully.
    error('Expected failure did not occur');
end