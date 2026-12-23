% Validate_ComputeRegionalFeatures - Validate regional
% and interregional functional feature computation.
%
% Description:
%   Validates GSPTB_ComputeRegionalFeatures using synthetic
%   functional time courses and representative empirical
%   graph spectrally filtered HCP functional acquisitions.
%
%   The validation assesses mathematical correctness,
%   zero-variance handling, the distinction between
%   centered variance and uncentered energy, selective
%   feature computation, numerical precision and exact
%   reproducibility relative to the original implementation.
%
% Configuration:
%   Root         - Path to the Paper 3 Inputs directory.
%
%   RunEmpirical - Logical flag indicating whether empirical
%                  validation should be performed.
%                  Default: true.
%
% Validation tests:
%   Test 1  - Functional connectivity and covariance.
%   Test 2  - Regional variance and energy.
%   Test 3  - Constant and zero-variance signals.
%   Test 4  - Absolute zero-variance threshold.
%   Test 5  - Temporal offset and amplitude scaling.
%   Test 6  - Single-region signals.
%   Test 7  - Selective feature computation.
%   Test 8  - Numerical precision conventions.
%   Test 9  - Rejection of invalid inputs.
%   Test 10 - Original implementation agreement.
%   Test 11 - Empirical validation using HCP data.
%
% Notes:
%   - Synthetic data are generated using a fixed random seed.
%   - Mathematical comparisons use a tolerance of 1e-10
%     to accommodate double-precision numerical roundoff.
%   - Comparisons with the original implementation require
%     exact numerical equality.
%   - Selective variance computation is compared with the
%     covariance-based computation within numerical tolerance.
%   - Empirical validation uses ten evenly spaced participant
%     positions, both resting-state sessions and eight
%     representative spectral cutoffs.
%   - Empirical reconstruction reproduces the original
%     single-precision spectral caching convention.
%   - Feature vectorization, kernel construction and
%     behavioral prediction are not assessed.
%
% Dependencies:
%   GSPTB_ComputeRegionalFeatures
%   GSPTB_ComputeRegionalFeatures_Original
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics
%   Statistics and Machine Learning Toolbox (corr).



%% 0. Initialization

clear;

clc;

% Ensure reproducibility of the synthetic data.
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

% Generate functional time courses with nonzero temporal means.
X = randn(T,R)+linspace(-2,2,R);

% Numerical tolerance for mathematical comparisons.
Tol = 1e-10;



%% 1. Functional connectivity and covariance

[F,C,V,E] = GSPTB_ComputeRegionalFeatures(X);

% Independently compute sample covariance using
% temporally centered regional time courses.
XCentered = X-mean(X,1);

ExpectedC = (XCentered'*XCentered)/(T-1);

% Derive Pearson correlation from sample covariance.
ExpectedStd = sqrt(diag(ExpectedC));

ExpectedF = ExpectedC./(ExpectedStd*ExpectedStd');

Check(C,ExpectedC,Tol);

Check(F,ExpectedF,Tol);

% Verify matrix symmetry.
Check(F,F',Tol);

Check(C,C',Tol);

% Nondegenerate regional signals have unit FC diagonal.
Check(diag(F),ones(R,1),Tol);

fprintf('Test 1: FC and covariance -- PASS\n');



%% 2. Regional variance and energy

% Independently compute regional sample variance.
ExpectedV = sum(XCentered.^2,1)/(T-1);

% Independently compute regional mean squared amplitude.
ExpectedE = sum(X.^2,1)/T;

Check(V,ExpectedV,Tol);

Check(E,ExpectedE,Tol);

% Variance must agree exactly with the covariance diagonal.
assert(isequal(V,diag(C)'), ...
    'Regional variance and covariance diagonal differ.');

% Uncentered energy decomposes into population variance
% and the squared temporal mean.
ExpectedE = ((T-1)/T)*V+mean(X,1).^2;

EnergyIdentityError = max(abs(E-ExpectedE));

Check(E,ExpectedE,Tol);

fprintf('Test 2: Regional variance and energy -- PASS\n');



%% 3. Constant and zero-variance signals

% Introduce constant zero and nonzero regional signals.
Z = X;

Z(:,1) = 0;

Z(:,2) = 3;

Z(:,3) = -2;

[FZ,CZ,VZ,EZ] = GSPTB_ComputeRegionalFeatures(Z);

% All FC entries involving constant regions must be zero.
assert(all(FZ(1:3,:) == 0,'all') && ...
    all(FZ(:,1:3) == 0,'all'), ...
    'Incorrect FC zero-variance correction.');

% All covariance entries involving constant regions
% must also be zero.
assert(all(CZ(1:3,:) == 0,'all') && ...
    all(CZ(:,1:3) == 0,'all'), ...
    'Incorrect covariance zero-variance correction.');

% Constant regions must have zero regional variance.
assert(all(VZ(1:3) == 0), ...
    'Incorrect regional variance correction.');

% Nonzero constant signals retain nonzero energy.
assert(isequal(EZ(1:3),[0,9,4]), ...
    'Incorrect constant-signal energy.');

% Nondegenerate regions must remain unaffected.
Check(FZ(4:end,4:end),F(4:end,4:end),Tol);

Check(CZ(4:end,4:end),C(4:end,4:end),Tol);

Check(VZ(4:end),V(4:end),Tol);

Check(EZ(4:end),E(4:end),Tol);

% An entirely zero signal must yield zero for all features.
[F0,C0,V0,E0] = GSPTB_ComputeRegionalFeatures(zeros(T,R));

assert(isequal(F0,zeros(R)), ...
    'Nonzero FC for an entirely zero signal.');

assert(isequal(C0,zeros(R)), ...
    'Nonzero covariance for an entirely zero signal.');

assert(isequal(V0,zeros(1,R)), ...
    'Nonzero variance for an entirely zero signal.');

assert(isequal(E0,zeros(1,R)), ...
    'Nonzero energy for an entirely zero signal.');

fprintf('Test 3: Constant and zero-variance signals -- PASS\n');



%% 4. Absolute zero-variance threshold

% Construct signals with temporal standard deviations
% well below and well above double-precision epsilon.
Base = (-1).^(1:T)';

Z = [Base*(eps/10),Base*(10*eps),X(:,3:end)];

assert(std(Z(:,1),0,1) < eps, ...
    'Invalid below-threshold test signal.');

assert(std(Z(:,2),0,1) > eps, ...
    'Invalid above-threshold test signal.');

[FZ,CZ,VZ,EZ] = GSPTB_ComputeRegionalFeatures(Z);

% The below-threshold region must undergo correction.
assert(all(FZ(1,:) == 0) && all(FZ(:,1) == 0), ...
    'Below-threshold FC correction failed.');

assert(all(CZ(1,:) == 0) && all(CZ(:,1) == 0), ...
    'Below-threshold covariance correction failed.');

assert(VZ(1) == 0, ...
    'Below-threshold variance correction failed.');

% Its uncentered energy must remain strictly positive.
assert(EZ(1) > 0, ...
    'Zero-variance correction incorrectly altered energy.');

% The above-threshold region must remain nondegenerate.
assert(abs(FZ(2,2)-1) <= Tol, ...
    'Above-threshold FC was incorrectly corrected.');

assert(CZ(2,2) > 0 && VZ(2) > 0, ...
    'Above-threshold variance was incorrectly corrected.');

fprintf('Test 4: Absolute zero-variance threshold -- PASS\n');



%% 5. Temporal offset and amplitude scaling

% Temporal offsets must not change correlation,
% covariance or regional variance.
Offset = linspace(1,3,R);

Z = X+Offset;

[FO,CO,VO,EO] = GSPTB_ComputeRegionalFeatures(Z);

Check(FO,F,Tol);

Check(CO,C,Tol);

Check(VO,V,Tol);

% Uncentered energy changes according to the temporal
% mean and the applied offset.
ExpectedE = E+2*Offset.*mean(X,1)+Offset.^2;

Check(EO,ExpectedE,Tol);

% Positive amplitude scaling leaves Pearson correlation
% unchanged while scaling second-order features.
Scale = linspace(0.5,2,R);

Z = X.*Scale;

[FS,CS,VS,ES] = GSPTB_ComputeRegionalFeatures(Z);

Check(FS,F,Tol);

Check(CS,C.*(Scale'*Scale),Tol);

Check(VS,V.*Scale.^2,Tol);

Check(ES,E.*Scale.^2,Tol);

fprintf('Test 5: Temporal offset and amplitude scaling -- PASS\n');



%% 6. Single-region signals

% Verify feature dimensions and values when R = 1.
Z = [1;2;3;4;5];

[FZ,CZ,VZ,EZ] = GSPTB_ComputeRegionalFeatures(Z);

Check(FZ,1,Tol);

Check(CZ,2.5,Tol);

Check(VZ,2.5,Tol);

Check(EZ,11,Tol);

% A constant single-region signal must also be supported.
[FZ,CZ,VZ,EZ] = GSPTB_ComputeRegionalFeatures( ...
    2*ones(T,1));

assert(FZ == 0 && CZ == 0 && VZ == 0 && EZ == 4, ...
    'Incorrect constant single-region features.');

fprintf('Test 6: Single-region signals -- PASS\n');



%% 7. Selective feature computation

% Evaluate all 15 nonempty subsets of the four supported
% feature representations.
Names = {'fc','covariance','variance','energy'};

Expected = {F,C,V,E};

NumSelective = 0;

MaxSelectiveVarianceError = 0;

for Mask = 1:15

    Requested = logical(bitget(Mask,1:4));

    Outputs = cell(1,4);

    [Outputs{:}] = GSPTB_ComputeRegionalFeatures( ...
        X,Names(Requested));

    for f = 1:4

        if Requested(f)

            if f == 3 && ~Requested(2)

                % Direct variance computation is mathematically
                % equivalent to the covariance diagonal, but
                % exact floating-point equality is not required.
                Check(Outputs{f},Expected{f},Tol);

                d = max(abs(Outputs{f}-Expected{f}));

                MaxSelectiveVarianceError = max( ...
                    MaxSelectiveVarianceError,d);

            else

                % All other requested features must reproduce
                % the default computation exactly.
                assert(isequal(Outputs{f},Expected{f}), ...
                    'Selective feature computation mismatch.');
            end

        else

            assert(isempty(Outputs{f}), ...
                'Unrequested feature was computed.');
        end
    end

    NumSelective = NumSelective+1;
end

% Verify direct variance computation for degenerate signals.
Z = X;

Z(:,1) = 3;

Z(:,2) = (-1).^(1:T)'*(eps/10);

[~,~,VAll,~] = GSPTB_ComputeRegionalFeatures(Z);

[~,~,VOnly,~] = GSPTB_ComputeRegionalFeatures( ...
    Z,{'variance'});

Check(VOnly,VAll,Tol);

assert(all(VOnly(1:2) == 0), ...
    'Selective variance correction failed.');

MaxSelectiveVarianceError = max( ...
    MaxSelectiveVarianceError,max(abs(VOnly-VAll)));

% Verify case-insensitive string input and repeated names.
[~,~,~,EOnly] = GSPTB_ComputeRegionalFeatures( ...
    X,["ENERGY","energy"]);

assert(isequal(EOnly,E), ...
    'Feature name normalization failed.');

fprintf('Test 7: Selective feature computation -- PASS\n');



%% 8. Numerical precision conventions

% The new function always computes features in double
% precision, including for single-precision inputs.
Z = single(X);

[A,B,D,G] = GSPTB_ComputeRegionalFeatures(Z);

[AR,BR,DR,GR] = GSPTB_ComputeRegionalFeatures_Original( ...
    double(Z));

assert(isa(A,'double') && isa(B,'double') && ...
    isa(D,'double') && isa(G,'double'), ...
    'Incorrect output precision.');

assert(isequal(A,AR) && isequal(B,BR) && ...
    isequal(D,DR) && isequal(G,GR), ...
    'Numerical precision convention mismatch.');

PrecisionError = max([max(abs(A(:)-AR(:))), ...
    max(abs(B(:)-BR(:))), ...
    max(abs(D(:)-DR(:))), ...
    max(abs(G(:)-GR(:)))]);

fprintf('Test 8: Numerical precision -- PASS\n');



%% 9. Rejection of invalid inputs

% Insufficient number of time points.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    X(1:2,:)),'At least three time points');

% Empty functional data.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    zeros(T,0)),'');

% Nonfinite functional values.
Z = X;

Z(1,1) = NaN;

MustFail(@() GSPTB_ComputeRegionalFeatures(Z),'');

Z(1,1) = Inf;

MustFail(@() GSPTB_ComputeRegionalFeatures(Z),'');

% Complex functional data.
MustFail(@() GSPTB_ComputeRegionalFeatures(X+1i),'');

% Invalid functional data dimensions.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    repmat(X,1,1,2)),'');

% Unsupported feature name.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    X,{'unknown'}),'Unsupported feature name');

% Empty feature selection.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    X,{}),'FeatureNames must');

% Invalid feature selection type.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    X,123),'FeatureNames must');

% Nonvector feature selection.
MustFail(@() GSPTB_ComputeRegionalFeatures( ...
    X,{'fc','energy';'variance','covariance'}), ...
    'FeatureNames must');

fprintf('Test 9: Invalid inputs -- PASS\n');



%% 10. Original implementation agreement

% Construct representative synthetic signal configurations.
ZConstant = X;

ZConstant(:,1) = 0;

ZConstant(:,2) = 3;

ZTiny = X;

ZTiny(:,1) = (-1).^(1:T)'*(eps/10);

ZTiny(:,2) = (-1).^(1:T)'*(10*eps);

Signals = {X, ...
    X-mean(X,1), ...
    X+3, ...
    ZConstant, ...
    ZTiny, ...
    zeros(T,R), ...
    ones(T,R), ...
    X(:,1)*randn(1,R), ...
    X(:,1), ...
    double(single(X))};

NumSynthetic = numel(Signals);

SyntheticResults = zeros(NumSynthetic,4);

% Require exact agreement for all four representations.
for n = 1:NumSynthetic

    SyntheticResults(n,:) = Compare(Signals{n});
end

fprintf('Test 10: Original implementation agreement -- PASS\n');

fprintf('Synthetic feature configurations: %d\n', ...
    NumSynthetic);

fprintf('Selective feature configurations: %d\n', ...
    NumSelective);

fprintf('Selective variance max error: %.9g\n', ...
    MaxSelectiveVarianceError);

fprintf('Precision convention max error: %.9g\n', ...
    PrecisionError);

fprintf('Synthetic original max FC error: %.9g\n', ...
    max(SyntheticResults(:,1)));

fprintf('Synthetic original max covariance error: %.9g\n', ...
    max(SyntheticResults(:,2)));

fprintf('Synthetic original max variance error: %.9g\n', ...
    max(SyntheticResults(:,3)));

fprintf('Synthetic original max energy error: %.9g\n', ...
    max(SyntheticResults(:,4)));



%% 11. Empirical validation

if RunEmpirical


    %% 11.1. Data loading and configuration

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

    % Representative spectral cutoffs spanning the spectrum.
    KValues = unique([1,5, ...
        round(R*[0.1,0.25,0.5,0.75,0.9]),R]);

    % Each participant-session-cutoff configuration
    % is evaluated for both filtering directions.
    N = Data.NumSubjects*numel(Cfg.Tasks.Names)* ...
        numel(KValues)*2;

    % Store maximum absolute differences:
    %
    %   Column 1: Functional connectivity.
    %   Column 2: Covariance.
    %   Column 3: Regional variance.
    %   Column 4: Regional energy.
    Results = zeros(N,4);

    % Store differences attributable to direct variance
    % computation instead of covariance diagonal extraction.
    SelectiveVarianceResults = zeros(N,1);

    Row = 0;


    %% 11.2. Construction of rectangular spectral filters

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


    %% 11.3. Participant-wise validation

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

            % Reproduce the original Layer 7 caching convention.
            XHatCache = single(XHat);

            % Evaluate all representative spectral cutoffs
            % and both filtering directions.
            for k = 1:numel(KValues)

                for direction = 1:2

                    h = Filters{k,direction};

                    % Reconstruct filtered regional time courses
                    % from the quantized Fourier coefficients.
                    XFiltered = GSPTB_ReconstructFilteredSignal( ...
                        U,XHatCache,h);

                    Row = Row+1;

                    % Require exact agreement for all four
                    % original feature representations.
                    Results(Row,:) = Compare(XFiltered);


                    % Independently evaluate the selective
                    % regional variance computation.
                    [~,~,VAll,~] = ...
                        GSPTB_ComputeRegionalFeatures(XFiltered);

                    [~,~,VOnly,~] = ...
                        GSPTB_ComputeRegionalFeatures( ...
                            XFiltered,{'variance'});

                    % Use a scale-aware tolerance for empirical
                    % variance values of different magnitudes.
                    d = max(abs(VOnly-VAll));

                    VarianceScale = max(1,max(abs(VAll)));

                    assert(d <= Tol*VarianceScale, ...
                        'Selective variance tolerance exceeded.');

                    % The zero-variance convention must be
                    % reproduced exactly.
                    assert(isequal(VOnly == 0,VAll == 0), ...
                        'Selective variance zero pattern mismatch.');

                    SelectiveVarianceResults(Row) = d;
                end
            end
        end

        fprintf(['Participant %d/%d (HCP %d): ' ...
            '%.2f seconds -- PASS\n'], ...
            s,Data.NumSubjects,Data.SubjectIndices(s), ...
            toc(SubjectTimer));
    end


    %% 11.4. Empirical validation summary

    assert(Row == N, ...
        'Unexpected number of empirical configurations.');

    fprintf('\nEmpirical validation summary:\n');

    fprintf('Empirical configurations: %d\n',Row);

    fprintf('Exact original FC matches: %d/%d\n', ...
        sum(Results(:,1) == 0),Row);

    fprintf('Exact original covariance matches: %d/%d\n', ...
        sum(Results(:,2) == 0),Row);

    fprintf('Exact original variance matches: %d/%d\n', ...
        sum(Results(:,3) == 0),Row);

    fprintf('Exact original energy matches: %d/%d\n', ...
        sum(Results(:,4) == 0),Row);

    fprintf('Empirical original max FC error: %.9g\n', ...
        max(Results(:,1)));

    fprintf('Empirical original max covariance error: %.9g\n', ...
        max(Results(:,2)));

    fprintf('Empirical original max variance error: %.9g\n', ...
        max(Results(:,3)));

    fprintf('Empirical original max energy error: %.9g\n', ...
        max(Results(:,4)));

    fprintf('Empirical selective variance max error: %.9g\n', ...
        max(SelectiveVarianceResults));

    fprintf(['Empirical selective variance median ' ...
        'of maxima: %.9g\n'],median(SelectiveVarianceResults));

    fprintf('Test 11: Empirical validation -- PASS\n');
end



%% 12. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Variance-energy identity max error: %.9g\n', ...
    EnergyIdentityError);

if RunEmpirical

    fprintf('Tests passed: 11/11\n');

else

    fprintf('Synthetic tests passed: 10/10\n');

    fprintf('Empirical validation was not performed.\n');
end

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



%% Local functions

function d = Compare(X)
% Compare - Compare regional features with the original
% implementation.
%
% Inputs:
%   X - Double-precision regional functional time courses.
%
% Outputs:
%   d - 1-by-4 vector containing the maximum absolute
%       differences for functional connectivity, covariance,
%       regional variance and regional energy.
%
% Notes:
%   Exact numerical agreement is required for all four
%   feature representations.



    %% 1. Feature computation

    [F,C,V,E] = GSPTB_ComputeRegionalFeatures(X);

    [FR,CR,VR,ER] = ...
        GSPTB_ComputeRegionalFeatures_Original(X);



    %% 2. Exact numerical comparison

    assert(isequal(F,FR), ...
        'Original functional connectivity mismatch.');

    assert(isequal(C,CR), ...
        'Original covariance mismatch.');

    assert(isequal(V,VR), ...
        'Original regional variance mismatch.');

    assert(isequal(E,ER), ...
        'Original regional energy mismatch.');



    %% 3. Maximum absolute differences

    d = [max(abs(F(:)-FR(:))), ...
         max(abs(C(:)-CR(:))), ...
         max(abs(V(:)-VR(:))), ...
         max(abs(E(:)-ER(:)))];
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