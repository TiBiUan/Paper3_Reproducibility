% Validate_ReconstructFilteredSignal - Validate weighted
% graph spectral reconstruction.
%
% Description:
%   Validates GSPTB_ReconstructFilteredSignal using synthetic
%   Fourier coefficients and representative empirical HCP
%   functional acquisitions.
%
%   The validation assesses spectral weighting, full and
%   empty spectral support, rectangular and smooth filters,
%   preservation of spectral energy relationships,
%   numerical precision, input validation and exact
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
%   Test 1  - Identity harmonic basis.
%   Test 2  - Full and empty spectral support.
%   Test 3  - Rectangular spectral filtering.
%   Test 4  - Smooth spectral weighting.
%   Test 5  - Spectral energy relationships.
%   Test 6  - Weight orientation and single-frame signals.
%   Test 7  - Numerical precision conventions.
%   Test 8  - Rejection of invalid inputs.
%   Test 9  - Original implementation and cache agreement.
%   Test 10 - Empirical validation using HCP data.
%
% Notes:
%   - Synthetic data are generated using a fixed random seed.
%   - Mathematical comparisons use a tolerance of 1e-10
%     to accommodate double-precision numerical roundoff.
%   - Comparisons with the original implementation require
%     exact numerical equality.
%   - Cached Fourier coefficients are generated using
%     the original single-precision caching convention.
%   - Agreement with the original implementation is
%     assessed separately for cached and unquantized
%     Fourier coefficients.
%   - Differences between cached and unquantized signal
%     reconstructions are characterized but are not
%     required to be zero.
%   - Empirical validation uses ten evenly spaced participant
%     positions, both resting-state sessions and eight
%     representative spectral cutoffs for the reference atlas.
%   - Downstream feature extraction and behavioral prediction
%     are not assessed by this validation.
%
% Dependencies:
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_ReconstructFilteredSignal_Original
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics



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

% Generate a random orthonormal harmonic basis.
[U,~] = qr(randn(R));

% Generate synthetic regional time courses.
Y = randn(T,R);

% Compute the corresponding graph Fourier coefficients.
XHat = Y*U;

% Generate a smooth spectral weighting vector.
h = linspace(1,0,R)';

% Numerical tolerance for mathematical comparisons.
Tol = 1e-10;



%% 1. Identity harmonic basis

% With an identity harmonic basis, spectral weighting
% directly scales the individual regional time courses.
A = GSPTB_ReconstructFilteredSignal(eye(R),Y,h);

% Independently construct the expected regional signal.
Expected = Y.*h';

Check(A,Expected,Tol);

fprintf('Test 1: Identity basis -- PASS\n');



%% 2. Full and empty spectral support

% An all-one filter must reconstruct the original
% regional time courses.
A = GSPTB_ReconstructFilteredSignal( ...
    U,XHat,ones(R,1));

Check(A,Y,Tol);

% An all-zero filter must produce an exactly zero signal.
A = GSPTB_ReconstructFilteredSignal( ...
    U,XHat,zeros(R,1));

assert(isequal(A,zeros(T,R)), ...
    'Empty spectral support produced a nonzero signal.');

fprintf('Test 2: Full and empty spectral support -- PASS\n');



%% 3. Rectangular spectral filtering

% Consider single-harmonic, nonoverlapping, complementary,
% overlapping and full-spectrum filtering configurations.
for K = [1,4,6,9,R]

    % Construct binary low- and high-frequency filters.
    hL = zeros(R,1);

    hL(1:K) = 1;

    hH = zeros(R,1);

    hH(end-K+1:end) = 1;

    % Reconstruct the filtered regional time courses.
    A = GSPTB_ReconstructFilteredSignal(U,XHat,hL);

    B = GSPTB_ReconstructFilteredSignal(U,XHat,hH);

    % Independently reconstruct the signals using
    % only the explicitly retained harmonics.
    ExpectedLow = XHat(:,1:K)*U(:,1:K)';

    ExpectedHigh = XHat(:,end-K+1:end)*U(:,end-K+1:end)';

    Check(A,ExpectedLow,Tol);

    Check(B,ExpectedHigh,Tol);
end

fprintf('Test 3: Rectangular filtering -- PASS\n');



%% 4. Smooth spectral weighting

% Reconstruct the signal using smooth spectral weights.
A = GSPTB_ReconstructFilteredSignal(U,XHat,h);

% Independently compute the reconstruction using
% an explicit diagonal weighting matrix.
Expected = XHat*diag(h)*U';

Check(A,Expected,Tol);

% Project the reconstructed signal back into the
% harmonic domain.
Recovered = A*U;

% The recovered coefficients must correspond to
% the original coefficients multiplied by the weights.
ExpectedCoefficients = XHat.*h';

Check(Recovered,ExpectedCoefficients,Tol);

fprintf('Test 4: Smooth spectral weighting -- PASS\n');



%% 5. Spectral energy relationships

% For an orthonormal harmonic basis, the energy of the
% reconstructed signal must equal the energy of the
% weighted Fourier coefficients.
A = GSPTB_ReconstructFilteredSignal(U,XHat,h);

EnergyRegional = sum(A(:).^2);

% Spectral weights enter the energy computation squared.
EnergySpectral = sum(sum(XHat.^2.*(h'.^2)));

% Compute the relative total energy discrepancy.
EnergyError = abs(EnergyRegional-EnergySpectral)/ ...
    EnergySpectral;

assert(EnergyError <= Tol, ...
    'Total spectral energy relationship failed.');

% Verify the same relationship independently at
% each time point.
EnergyRegional = sum(A.^2,2);

EnergySpectral = sum(XHat.^2.*(h'.^2),2);

RelativeError = abs(EnergyRegional-EnergySpectral)./ ...
    EnergySpectral;

assert(max(RelativeError) <= Tol, ...
    'Frame-wise spectral energy relationship failed.');

% Because all spectral weights lie within [0,1],
% filtering cannot increase the total signal energy.
EnergyOriginal = sum(XHat(:).^2);

EnergyFiltered = sum(A(:).^2);

assert(EnergyFiltered <= EnergyOriginal*(1+Tol), ...
    'Filtering increased total signal energy.');

fprintf('Test 5: Spectral energy relationships -- PASS\n');



%% 6. Weight orientation and single-frame signals

% Row and column spectral weighting vectors must
% produce exactly identical reconstructions.
A = GSPTB_ReconstructFilteredSignal(U,XHat,h);

B = GSPTB_ReconstructFilteredSignal(U,XHat,h');

assert(isequal(A,B), ...
    'Spectral weight orientation mismatch.');

% Spectral reconstruction is mathematically valid
% even for a single time point.
A = GSPTB_ReconstructFilteredSignal(U,XHat(1,:),h);

Expected = (XHat(1,:).*h')*U';

Check(A,Expected,Tol);

assert(isequal(size(A),[1,R]), ...
    'Incorrect single-frame output dimensions.');

% A one-region harmonic basis is also permitted.
A = GSPTB_ReconstructFilteredSignal(1,[2;4;6],0.5);

Check(A,[1;2;3],Tol);

fprintf('Test 6: Weight orientation and signal size -- PASS\n');



%% 7. Numerical precision conventions

% Consider both single- and double-precision versions
% of the harmonic basis, Fourier coefficients and weights.
%
% This yields eight numerical precision configurations.
NumPrecision = 0;

MaxPrecisionError = 0;

for BasisMode = 1:2

    UBasis = U;

    if BasisMode == 2

        UBasis = single(UBasis);
    end

    for CoefficientMode = 1:2

        Z = XHat;

        if CoefficientMode == 2

            Z = single(Z);
        end

        for WeightMode = 1:2

            Weights = h;

            if WeightMode == 2

                Weights = single(Weights);
            end

            % Compute the reconstructed regional signal.
            A = GSPTB_ReconstructFilteredSignal( ...
                UBasis,Z,Weights);

            % Independently reproduce the expected
            % double-precision computation.
            Expected = (double(Z).*double(Weights)')* ...
                double(UBasis)';

            % Reconstruction must always return double
            % precision, regardless of input precision.
            assert(isa(A,'double'), ...
                'Incorrect reconstruction precision.');

            % Require exact agreement with the expected
            % numerical precision convention.
            assert(isequal(A,Expected), ...
                'Numerical precision convention mismatch.');

            NumPrecision = NumPrecision+1;

            MaxPrecisionError = max(MaxPrecisionError, ...
                max(abs(A(:)-Expected(:))));
        end
    end
end

fprintf('Test 7: Numerical precision -- PASS\n');



%% 8. Rejection of invalid inputs

% Nonsquare harmonic basis.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U(:,1:end-1),XHat,h),'');

% Nonfinite harmonic basis.
UInvalid = U;

UInvalid(1,1) = NaN;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    UInvalid,XHat,h),'');

% Complex harmonic basis.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U+1i,XHat,h),'');

% Incorrect number of Fourier coefficients.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat(:,1:end-1),h),'');

% Empty Fourier coefficient matrix.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,zeros(0,R),h),'');

% Nonfinite Fourier coefficients.
Z = XHat;

Z(1,1) = NaN;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,Z,h),'');

Z(1,1) = Inf;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,Z,h),'');

% Complex Fourier coefficients.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat+1i,h),'');

% Incorrect number of spectral weights.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,h(1:end-1)),'');

% Spectral weights supplied as a nonvector array.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,reshape(h,3,4)),'');

% Negative spectral weight.
Weights = h;

Weights(1) = -0.1;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,Weights),'');

% Spectral weight exceeding one.
Weights = h;

Weights(1) = 1.1;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,Weights),'');

% Nonfinite spectral weights.
Weights = h;

Weights(1) = NaN;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,Weights),'');

Weights(1) = Inf;

MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,Weights),'');

% Complex spectral weights.
MustFail(@() GSPTB_ReconstructFilteredSignal( ...
    U,XHat,h+1i),'');

fprintf('Test 8: Invalid inputs -- PASS\n');



%% 9. Original implementation and cache agreement

% Construct a collection of representative spectral
% weighting vectors.
Filters = {zeros(R,1),ones(R,1),h,1-h,rand(R,1)};

% Add rectangular low- and high-frequency filters.
for K = [1,4,6,9,R]

    hL = zeros(R,1);

    hL(1:K) = 1;

    hH = zeros(R,1);

    hH(end-K+1:end) = 1;

    Filters{end+1} = hL;

    Filters{end+1} = hH;
end

% Initialize comparison statistics.
NumSynthetic = numel(Filters);

SyntheticResults = zeros(NumSynthetic,3);

% Compare the revised and original implementations
% before and after single-precision cache conversion.
for f = 1:NumSynthetic

    Weights = Filters{f};

    [SyntheticResults(f,1), ...
     SyntheticResults(f,2), ...
     SyntheticResults(f,3)] = Compare(U,XHat,Weights);
end

fprintf('Test 9: Original and cache agreement -- PASS\n');

fprintf('Synthetic precision configurations: %d\n', ...
    NumPrecision);

fprintf('Synthetic precision convention max error: %.9g\n', ...
    MaxPrecisionError);

fprintf('Synthetic filter configurations: %d\n', ...
    NumSynthetic);

fprintf('Synthetic unquantized original max error: %.9g\n', ...
    max(SyntheticResults(:,1)));

fprintf('Synthetic cached original max error: %.9g\n', ...
    max(SyntheticResults(:,2)));

fprintf('Synthetic cache quantization max difference: %.9g\n', ...
    max(SyntheticResults(:,3)));



%% 10. Empirical validation

if RunEmpirical


    %% 10.1. Data loading and configuration

    Cfg = GSPTB_Paper3Config();

    % Select ten approximately evenly spaced participant
    % positions from the complete HCP cohort.
    Cfg.Data.ToLoad = round(linspace(1,875,10));

    % Initialize the reference atlas configuration.
    [~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Load functional and structural data.
    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

    % Number of retained regions.
    R = Data.NumRegions;

    Threshold = Cfg.Data.ScrubbingThreshold;

    % Representative spectral cutoffs spanning the spectrum.
    KValues = unique([1,5, ...
        round(R*[0.1,0.25,0.5,0.75,0.9]),R]);


    %% 10.2. Construction of empirical spectral filters

    % Include rectangular and smoothly weighted filters.
    %
    % The smooth filters use cosine transitions and
    % serve as representative nonbinary weighting vectors.
    % They are not intended to reproduce the complete
    % filter design machinery of Layer 6.
    Filters = cell(numel(KValues),4);

    for k = 1:numel(KValues)

        K = KValues(k);

        % Rectangular low-frequency filter.
        hL = zeros(R,1);

        hL(1:K) = 1;

        % Rectangular high-frequency filter.
        hH = zeros(R,1);

        hH(end-K+1:end) = 1;

        % Smooth low-frequency filter with support
        % restricted to the first K harmonics.
        hSmoothL = zeros(R,1);

        hSmoothL(1:K) = ...
            0.5*(1+cos(pi*(0:K-1)'/K));

        % Reverse the smooth weighting vector to obtain
        % the corresponding high-frequency filter.
        hSmoothH = flipud(hSmoothL);

        Filters(k,:) = {hL,hH,hSmoothL,hSmoothH};
    end

    % Total number of empirical reconstruction
    % configurations.
    N = Data.NumSubjects*numel(Cfg.Tasks.Names)* ...
        numel(Filters);

    % Store maximum absolute differences:
    %
    %   Column 1: Unquantized revised vs original.
    %   Column 2: Cached revised vs original.
    %   Column 3: Unquantized vs cached reconstruction.
    Results = zeros(N,3);

    Row = 0;


    %% 10.3. Participant-wise validation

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

            % Preserve the original displacement array layout.
            FD = Data.FramewiseDisplacement( ...
                :,s,(session-1)*2+(1:2));

            % Compute the unquantized Fourier coefficients
            % using the previously validated implementation.
            XHat = GSPTB_ComputeGraphFourierCoefficients( ...
                U,X,FD,Threshold);

            % Evaluate each representative spectral filter.
            for f = 1:numel(Filters)

                Weights = Filters{f};

                Row = Row+1;

                [Results(Row,1), ...
                 Results(Row,2), ...
                 Results(Row,3)] = Compare(U,XHat,Weights);
            end
        end

        fprintf(['Participant %d/%d (HCP %d): ' ...
            '%.2f seconds -- PASS\n'], ...
            s,Data.NumSubjects,Data.SubjectIndices(s), ...
            toc(SubjectTimer));
    end


    %% 10.4. Empirical validation summary

    assert(Row == N, ...
        'Unexpected number of empirical configurations.');

    fprintf('\nEmpirical validation summary:\n');

    fprintf('Empirical configurations: %d\n',Row);

    fprintf('Exact unquantized original matches: %d/%d\n', ...
        sum(Results(:,1) == 0),Row);

    fprintf('Exact cached original matches: %d/%d\n', ...
        sum(Results(:,2) == 0),Row);

    fprintf('Empirical unquantized original max error: %.9g\n', ...
        max(Results(:,1)));

    fprintf('Empirical cached original max error: %.9g\n', ...
        max(Results(:,2)));

    fprintf('Empirical cache quantization max difference: %.9g\n', ...
        max(Results(:,3)));

    fprintf(['Empirical cache quantization median ' ...
        'of maxima: %.9g\n'],median(Results(:,3)));

    fprintf('Test 10: Empirical validation -- PASS\n');
end



%% 11. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Relative total energy error: %.9g\n', ...
    EnergyError);

fprintf('Maximum relative frame-wise energy error: %.9g\n', ...
    max(RelativeError));

if RunEmpirical

    fprintf('Tests passed: 10/10\n');

else

    fprintf('Synthetic tests passed: 9/9\n');

    fprintf('Empirical validation was not performed.\n');
end

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



%% Local functions

function [d,dc,dq] = Compare(U,XHat,h)
% Compare - Compare revised and original spectral
% reconstruction implementations.
%
% Description:
%   Requires exact numerical agreement between the
%   revised and original implementations, both before
%   and after single-precision cache conversion.
%
%   Also characterizes the reconstruction differences
%   attributable to single-precision cache quantization.
%
% Inputs:
%   U    - Harmonic matrix.
%
%   XHat - Unquantized graph Fourier coefficients.
%
%   h    - Column spectral weighting vector.
%
% Outputs:
%   d    - Maximum absolute difference between revised
%          and original unquantized reconstructions.
%
%   dc   - Maximum absolute difference between revised
%          and original cached reconstructions.
%
%   dq   - Maximum absolute difference between revised
%          unquantized and cached reconstructions.



    %% 1. Unquantized reconstruction comparison

    A = GSPTB_ReconstructFilteredSignal(U,XHat,h);

    B = GSPTB_ReconstructFilteredSignal_Original(U,XHat,h);

    % Require exact numerical reproducibility.
    assert(isequal(A,B), ...
        'Original unquantized reconstruction mismatch.');

    d = max(abs(A(:)-B(:)));



    %% 2. Cached reconstruction comparison

    % Reproduce the single-precision caching convention
    % used in the original Layer 6 and Layer 7 scripts.
    XHatCache = single(XHat);

    assert(all(isfinite(XHatCache(:))), ...
        'Nonfinite cached Fourier coefficients.');

    % Reconstruct from the same quantized coefficients
    % using both implementations.
    ACached = GSPTB_ReconstructFilteredSignal( ...
        U,XHatCache,h);

    BCached = GSPTB_ReconstructFilteredSignal_Original( ...
        U,XHatCache,h);

    % Require exact agreement after cache quantization.
    assert(isequal(ACached,BCached), ...
        'Original cached reconstruction mismatch.');

    dc = max(abs(ACached(:)-BCached(:)));



    %% 3. Characterization of cache quantization

    % Quantify the reconstruction difference introduced
    % by storing Fourier coefficients in single precision.
    %
    % This difference is not an implementation error.
    dq = max(abs(A(:)-ACached(:)));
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