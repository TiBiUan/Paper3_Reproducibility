%% Validation of GSPTB_ComputeBandFilter
%
% Purpose:
%   Validate rectangular band-pass and band-stop
%   spectral filter construction.
%
%   Exhaustively verify all valid contiguous spectral
%   intervals at the reference parcellation resolution.
%
%   Additionally, verify spectral selectivity,
%   complementary reconstruction, orthogonal
%   projection properties, and input validation.
%
% Required inputs:
%   None. All tests use analytical or synthetic data.
%
% Manuscript correspondence:
%   Supporting utility for methodological extensions
%   beyond the filtering configurations reported in
%   Paper 3.



%% 1. Initialization

Tolerance = 1e-12;

R = 216;



%% Test 1 - Analytical spectral masks

% Interior band-pass interval.
h = GSPTB_ComputeBandFilter(6,2,4,1);

assert(isequal(h,[0;1;1;1;0;0]));

% Complementary band-stop interval.
h = GSPTB_ComputeBandFilter(6,2,4,2);

assert(isequal(h,[1;0;0;0;1;1]));

% Low-pass filtering.
h = GSPTB_ComputeBandFilter(6,1,3,1);

assert(isequal(h,[1;1;1;0;0;0]));

% High-pass filtering.
h = GSPTB_ComputeBandFilter(6,4,6,1);

assert(isequal(h,[0;0;0;1;1;1]));

% High-pass filtering through band-stop.
h = GSPTB_ComputeBandFilter(6,1,3,2);

assert(isequal(h,[0;0;0;1;1;1]));

% Low-pass filtering through band-stop.
h = GSPTB_ComputeBandFilter(6,4,6,2);

assert(isequal(h,[1;1;1;0;0;0]));

% Single retained harmonic.
h = GSPTB_ComputeBandFilter(6,3,3,1);

assert(isequal(h,[0;0;1;0;0;0]));

% Single suppressed harmonic.
h = GSPTB_ComputeBandFilter(6,3,3,2);

assert(isequal(h,[1;1;0;1;1;1]));

% Full-spectrum band-pass.
h = GSPTB_ComputeBandFilter(6,1,6,1);

assert(isequal(h,ones(6,1)));

% Scalar spectral representation.
h = GSPTB_ComputeBandFilter(1,1,1,1);

assert(isequal(h,1));

disp('Test 1 passed: analytical spectral masks.');



%% Test 2 - Exhaustive reference-resolution validation

NumIntervals = R*(R+1)/2;

NumExpectedPass = NumIntervals;

NumExpectedStop = NumIntervals-1;

NumExpectedConfigurations = ...
    NumExpectedPass+NumExpectedStop;

NumPass = 0;

NumStop = 0;

NumExactMatches = 0;

NumComplementaryMatches = 0;

MaxDifference = 0;

MaxComplementarityError = 0;

HarmonicIndices = (1:R).';

for StartIdx = 1:R

    for EndIdx = StartIdx:R

        % Independent analytical reference.
        InBand = ...
            HarmonicIndices >= StartIdx & ...
            HarmonicIndices <= EndIdx;

        BandWidth = EndIdx-StartIdx+1;


        % Band-pass filter.
        h_Pass = GSPTB_ComputeBandFilter( ...
            R,StartIdx,EndIdx,1);

        h_Pass_Original = ...
            GSPTB_ComputeBandFilter_Original( ...
                R,StartIdx,EndIdx,1);

        assert(isequal(size(h_Pass),[R,1]));

        assert(isa(h_Pass,'double'));

        assert(isreal(h_Pass));

        assert(all(isfinite(h_Pass)));

        assert(all(ismember(h_Pass,[0,1])));

        assert(isequal(h_Pass,double(InBand)));

        assert(nnz(h_Pass) == BandWidth);

        assert(isequal(h_Pass,h_Pass_Original));

        MaxDifference = max(MaxDifference, ...
            max(abs(h_Pass-h_Pass_Original)));

        NumPass = NumPass+1;

        NumExactMatches = NumExactMatches+1;


        % Full-spectrum band-stop is deliberately
        % excluded from the valid configurations.
        if BandWidth == R

            continue

        end


        % Band-stop filter.
        h_Stop = GSPTB_ComputeBandFilter( ...
            R,StartIdx,EndIdx,2);

        h_Stop_Original = ...
            GSPTB_ComputeBandFilter_Original( ...
                R,StartIdx,EndIdx,2);

        assert(isequal(size(h_Stop),[R,1]));

        assert(isa(h_Stop,'double'));

        assert(isreal(h_Stop));

        assert(all(isfinite(h_Stop)));

        assert(all(ismember(h_Stop,[0,1])));

        assert(isequal(h_Stop,double(~InBand)));

        assert(nnz(h_Stop) == R-BandWidth);

        assert(isequal(h_Stop,h_Stop_Original));

        MaxDifference = max(MaxDifference, ...
            max(abs(h_Stop-h_Stop_Original)));

        NumStop = NumStop+1;

        NumExactMatches = NumExactMatches+1;


        % Complementarity and disjoint support.
        assert(isequal(h_Pass+h_Stop,ones(R,1)));

        assert(all(h_Pass.*h_Stop == 0));

        MaxComplementarityError = max( ...
            MaxComplementarityError, ...
            max(abs(h_Pass+h_Stop-1)));

        NumComplementaryMatches = ...
            NumComplementaryMatches+1;
    end
end

assert(NumPass == NumExpectedPass);

assert(NumStop == NumExpectedStop);

assert(NumExactMatches == NumExpectedConfigurations);

assert(NumComplementaryMatches == NumExpectedStop);

fprintf('\nExhaustive validation summary:\n');

fprintf('Valid band-pass configurations: %d/%d\n', ...
    NumPass,NumExpectedPass);

fprintf('Valid band-stop configurations: %d/%d\n', ...
    NumStop,NumExpectedStop);

fprintf('Exact matches with original function: %d/%d\n', ...
    NumExactMatches,NumExpectedConfigurations);

fprintf('Complementary filter pairs: %d/%d\n', ...
    NumComplementaryMatches,NumExpectedStop);

fprintf('Maximum numerical difference: %.16g\n', ...
    MaxDifference);

fprintf('Maximum complementarity error: %.16g\n', ...
    MaxComplementarityError);

disp('Test 2 passed: exhaustive reference-resolution validation.');



%% Test 3 - Complementary reconstruction and projections

% Use reproducible synthetic data without changing
% the random state of subsequent analyses.
PreviousRNG = rng;

RestoreRNG = onCleanup(@() rng(PreviousRNG));

rng(42,'twister');

% Synthetic orthonormal harmonic basis.
[U,~] = qr(randn(R));

% Synthetic regional time courses.
T = 300;

X = randn(T,R);

% Graph Fourier transform.
XHat = X*U;

% Representative intervals:
%   Low-frequency interval
%   High-frequency interval
%   Interior interval
%   Single harmonic
%   Nearly complete spectrum
Intervals = [
    1       30;
    R-29    R;
    21      161;
    108     108;
    1       R-1
    ];

NumTestIntervals = size(Intervals,1);

SignalReconstructionError = nan(NumTestIntervals,1);

OperatorComplementarityError = nan(NumTestIntervals,1);

PassIdempotenceError = nan(NumTestIntervals,1);

StopIdempotenceError = nan(NumTestIntervals,1);

OperatorOrthogonalityError = nan(NumTestIntervals,1);

SignalOrthogonalityError = nan(NumTestIntervals,1);

EnergyConservationError = nan(NumTestIntervals,1);

PassSelectivityError = nan(NumTestIntervals,1);

StopSelectivityError = nan(NumTestIntervals,1);

PassImplementationError = nan(NumTestIntervals,1);

StopImplementationError = nan(NumTestIntervals,1);

SignalNorm = norm(X,'fro');

SignalEnergy = SignalNorm^2;

for c = 1:NumTestIntervals

    StartIdx = Intervals(c,1);

    EndIdx = Intervals(c,2);

    h_Pass = GSPTB_ComputeBandFilter( ...
        R,StartIdx,EndIdx,1);

    h_Stop = GSPTB_ComputeBandFilter( ...
        R,StartIdx,EndIdx,2);


    % Graph-domain filtering operators.
    G_Pass = U*diag(h_Pass)*U.';

    G_Stop = U*diag(h_Stop)*U.';


    % Symmetry.
    assert(norm(G_Pass-G_Pass.','fro') < Tolerance);

    assert(norm(G_Stop-G_Stop.','fro') < Tolerance);


    % Complementary operators.
    OperatorComplementarityError(c) = ...
        norm(G_Pass+G_Stop-eye(R),'fro');


    % Idempotence.
    PassIdempotenceError(c) = ...
        norm(G_Pass*G_Pass-G_Pass,'fro');

    StopIdempotenceError(c) = ...
        norm(G_Stop*G_Stop-G_Stop,'fro');


    % Orthogonality of complementary operators.
    OperatorOrthogonalityError(c) = ...
        norm(G_Pass*G_Stop,'fro');


    % Filter in the harmonic domain.
    X_Pass = (XHat.*h_Pass.')*U.';

    X_Stop = (XHat.*h_Stop.')*U.';


    % Complementary signal reconstruction.
    SignalReconstructionError(c) = ...
        norm(X-X_Pass-X_Stop,'fro')/SignalNorm;


    % Orthogonality of filtered signals.
    SignalOrthogonalityError(c) = ...
        abs(sum(X_Pass.*X_Stop,'all'))/SignalEnergy;


    % Conservation of total signal energy.
    FilteredEnergy = ...
        norm(X_Pass,'fro')^2+norm(X_Stop,'fro')^2;

    EnergyConservationError(c) = ...
        abs(SignalEnergy-FilteredEnergy)/SignalEnergy;


    % Spectral selectivity after reconstruction.
    XHat_Pass = X_Pass*U;

    XHat_Stop = X_Stop*U;

    PassSelectivityError(c) = ...
        norm(XHat_Pass-XHat.*h_Pass.','fro') / ...
        norm(XHat,'fro');

    StopSelectivityError(c) = ...
        norm(XHat_Stop-XHat.*h_Stop.','fro') / ...
        norm(XHat,'fro');


    % Equivalence with graph-domain filtering.
    PassImplementationError(c) = ...
        norm(X_Pass-X*G_Pass,'fro')/SignalNorm;

    StopImplementationError(c) = ...
        norm(X_Stop-X*G_Stop,'fro')/SignalNorm;
end

assert(all(OperatorComplementarityError < Tolerance));

assert(all(PassIdempotenceError < Tolerance));

assert(all(StopIdempotenceError < Tolerance));

assert(all(OperatorOrthogonalityError < Tolerance));

assert(all(SignalReconstructionError < Tolerance));

assert(all(SignalOrthogonalityError < Tolerance));

assert(all(EnergyConservationError < Tolerance));

assert(all(PassSelectivityError < Tolerance));

assert(all(StopSelectivityError < Tolerance));

assert(all(PassImplementationError < Tolerance));

assert(all(StopImplementationError < Tolerance));

disp('Test 3 passed: complementary reconstruction and projections.');



%% Test 4 - Equivalence with direct harmonic selection

KValues = unique([5:2:R,R]);

NumK = numel(KValues);

LowPassError = nan(NumK,1);

HighPassError = nan(NumK,1);

for k = 1:NumK

    K = KValues(k);

    % Low-pass spectral mask.
    h_Low = GSPTB_ComputeBandFilter(R,1,K,1);

    X_Low = (XHat.*h_Low.')*U.';

    % Direct selection of the first K harmonics.
    X_Low_Reference = ...
        XHat(:,1:K)*U(:,1:K).';

    LowPassError(k) = ...
        norm(X_Low-X_Low_Reference,'fro')/SignalNorm;


    % High-pass spectral mask.
    h_High = GSPTB_ComputeBandFilter( ...
        R,R-K+1,R,1);

    X_High = (XHat.*h_High.')*U.';

    % Direct selection of the last K harmonics.
    X_High_Reference = ...
        XHat(:,R-K+1:R)*U(:,R-K+1:R).';

    HighPassError(k) = ...
        norm(X_High-X_High_Reference,'fro')/SignalNorm;


    % At the terminal cutoff, both filters retain
    % the entire spectrum.
    if K == R

        assert(isequal(h_Low,ones(R,1)));

        assert(isequal(h_High,ones(R,1)));

        assert(norm(X-X_Low,'fro')/SignalNorm ...
            < Tolerance);

        assert(norm(X-X_High,'fro')/SignalNorm ...
            < Tolerance);
    end
end

assert(all(LowPassError < Tolerance));

assert(all(HighPassError < Tolerance));

fprintf('\nDirect harmonic selection summary:\n');

fprintf('Evaluated cutoffs per direction: %d\n',NumK);

fprintf('Maximum low-pass difference: %.16g\n', ...
    max(LowPassError));

fprintf('Maximum high-pass difference: %.16g\n', ...
    max(HighPassError));

disp('Test 4 passed: equivalence with direct harmonic selection.');



%% Test 5 - Invalid inputs

% Each row contains:
%   R, StartIdx, EndIdx, Mode
InvalidInputs = {
    0,       1,     1,     1;
    -6,      1,     3,     1;
    6.5,     1,     3,     1;
    Inf,     1,     3,     1;
    NaN,     1,     3,     1;
    [],      1,     3,     1;
    [6,7],   1,     3,     1;
    6+1i,    1,     3,     1;
    '6',     1,     3,     1;
    6,       0,     3,     1;
    6,       7,     7,     1;
    6,       1.5,   3,     1;
    6,       NaN,   3,     1;
    6,       1+1i,  3,     1;
    6,       [1,2], 3,     1;
    6,       4,     3,     1;
    6,       1,     7,     1;
    6,       1,     3.5,   1;
    6,       1,     Inf,   1;
    6,       1,     NaN,   1;
    6,       1,     [],    1;
    6,       1,     3+1i,  1;
    6,       1,     3,     0;
    6,       1,     3,     3;
    6,       1,     3,     1.5;
    6,       1,     3,     NaN;
    6,       1,     3,     Inf;
    6,       1,     3,     [];
    6,       1,     3,     [1,2];
    6,       1,     3,     1+1i;
    6,       1,     3,     '1'
    };

NumInvalidInputs = size(InvalidInputs,1);

NumRejected = 0;

for c = 1:NumInvalidInputs

    ErrorDetected = false;

    try

        GSPTB_ComputeBandFilter(InvalidInputs{c,:});

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected, ...
        'Invalid configuration %d was not rejected.',c);

    NumRejected = NumRejected+1;
end

fprintf('Test 5 passed: %d/%d invalid inputs rejected.\n', ...
    NumRejected,NumInvalidInputs);



%% Test 6 - Full-spectrum suppression

% Test the deliberately unsupported all-zero filter
% at multiple spectral resolutions.
TestResolutions = [1,6,68,114,216,446,504];

NumRejected = 0;

for c = 1:numel(TestResolutions)

    R_Current = TestResolutions(c);

    % Full-spectrum band-pass must remain valid.
    h = GSPTB_ComputeBandFilter( ...
        R_Current,1,R_Current,1);

    assert(isequal(h,ones(R_Current,1)));

    % Full-spectrum band-stop must be rejected.
    ErrorDetected = false;

    try

        GSPTB_ComputeBandFilter( ...
            R_Current,1,R_Current,2);

    catch ME

        ErrorDetected = contains(ME.message, ...
            'Filter cannot suppress the entire spectrum.');
    end

    assert(ErrorDetected, ...
        'Full-spectrum suppression was not rejected.');

    NumRejected = NumRejected+1;
end

fprintf('Test 6 passed: %d/%d full-spectrum stop filters rejected.\n', ...
    NumRejected,numel(TestResolutions));



%% 7. Numerical summary

MetricNames = {
    'Operator complementarity'
    'Band-pass idempotence'
    'Band-stop idempotence'
    'Operator orthogonality'
    'Signal reconstruction'
    'Signal orthogonality'
    'Energy conservation'
    'Band-pass spectral selectivity'
    'Band-stop spectral selectivity'
    'Band-pass implementation equivalence'
    'Band-stop implementation equivalence'
    'Direct low-pass harmonic selection'
    'Direct high-pass harmonic selection'
    };

MaximumErrors = [
    max(OperatorComplementarityError)
    max(PassIdempotenceError)
    max(StopIdempotenceError)
    max(OperatorOrthogonalityError)
    max(SignalReconstructionError)
    max(SignalOrthogonalityError)
    max(EnergyConservationError)
    max(PassSelectivityError)
    max(StopSelectivityError)
    max(PassImplementationError)
    max(StopImplementationError)
    max(LowPassError)
    max(HighPassError)
    ];

NumericalSummary = table( ...
    string(MetricNames), ...
    MaximumErrors, ...
    'VariableNames',{'Metric','MaximumError'});

disp(NumericalSummary);

% Restore the original random state.
clear RestoreRNG

disp('All band-filter validation tests passed.');


function h = GSPTB_ComputeBandFilter_Original(R,StartIdx,EndIdx,Mode)

    validateattributes(R,{'numeric'}, ...
        {'scalar','integer','positive'});

    validateattributes(StartIdx,{'numeric'}, ...
        {'scalar','integer','>=',1,'<=',R});

    validateattributes(EndIdx,{'numeric'}, ...
        {'scalar','integer','>=',StartIdx,'<=',R});

    assert(ismember(Mode,[1 2]), ...
        'Mode must be 1 (pass) or 2 (stop).');

    h = zeros(R,1);

    h(StartIdx:EndIdx) = 1;

    if Mode == 2
        h = 1-h;
    end

    assert(any(h), ...
        'Filter cannot suppress the entire spectrum.');
end