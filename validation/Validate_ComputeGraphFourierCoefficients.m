% Validate_ComputeGraphFourierCoefficients - Validate
% graph Fourier coefficient computation.
%
% Description:
%   Validates GSPTB_ComputeGraphFourierCoefficients using
%   synthetic functional time courses and representative
%   empirical HCP acquisitions.
%
%   The validation assesses spectral projection, signal
%   reconstruction, energy preservation, frame censoring,
%   numerical precision, input validation and numerical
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
%   Test 1 - Identity harmonic basis.
%   Test 2 - Spectral projection and reconstruction.
%   Test 3 - Preservation of signal energy.
%   Test 4 - Frame censoring and displacement array layout.
%   Test 5 - Nonfinite values in functional time courses.
%   Test 6 - Numerical precision conventions.
%   Test 7 - Rejection of invalid inputs.
%   Test 8 - Original implementation and cache agreement.
%   Test 9 - Empirical validation using HCP data.
%
% Notes:
%   - Synthetic data are generated using a fixed random seed.
%   - Mathematical comparisons use a tolerance of 1e-10
%     to accommodate double-precision numerical roundoff.
%   - Comparisons with the original implementation require
%     exact numerical equality.
%   - Single-precision cache comparisons require exact
%     numerical equality after conversion.
%   - Empirical validation uses ten evenly spaced participant
%     positions and both resting-state sessions.
%   - Downstream spectral filtering and behavioral prediction
%     are not assessed by this validation.
%
% Dependencies:
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ComputeGraphFourierCoefficients_Original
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

% Record total validation time.
Timer = tic;


% Synthetic data configuration.
R = 12;

T = 80;

Threshold = 0.5;

% Generate a random orthonormal harmonic basis.
[U,~] = qr(randn(R));

% Generate two independent functional acquisitions.
X = {randn(T,R),randn(T,R)};

% Initially retain all functional frames.
FD = zeros(T,2);

% Concatenate the unfiltered acquisitions.
Y = vertcat(X{:});

% Numerical tolerance for mathematical comparisons.
Tol = 1e-10;



%% 1. Identity harmonic basis

% Projection onto an identity basis must reproduce
% the concatenated functional time courses exactly.
XHat = GSPTB_ComputeGraphFourierCoefficients( ...
    eye(R),X,FD,Threshold);

assert(isequal(XHat,Y), ...
    'Identity-basis projection mismatch.');

assert(isa(XHat,'double'), ...
    'Fourier coefficients must be double precision.');

fprintf('Test 1: Identity basis -- PASS\n');



%% 2. Spectral projection and reconstruction

% Compute graph Fourier coefficients using a random
% orthonormal harmonic basis.
XHat = GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,FD,Threshold);

% Independently compute the Fourier coefficients.
Expected = Y*U;

Check(XHat,Expected,Tol);

% Reconstruct the original regional time courses.
YReconstructed = XHat*U';

Check(YReconstructed,Y,Tol);

fprintf('Test 2: Projection and reconstruction -- PASS\n');



%% 3. Preservation of signal energy

% An orthonormal graph Fourier transform must preserve
% the total squared norm of the functional signals.
EnergyRegional = sum(Y(:).^2);

EnergySpectral = sum(XHat(:).^2);

% Use a relative error to account for signal magnitude.
EnergyError = abs(EnergyRegional-EnergySpectral)/ ...
    EnergyRegional;

assert(EnergyError <= Tol, ...
    'Graph Fourier transform does not preserve energy.');


% Energy must also be preserved independently at
% each retained time point.
EnergyRegional = sum(Y.^2,2);

EnergySpectral = sum(XHat.^2,2);

RelativeError = abs(EnergyRegional-EnergySpectral)./ ...
    EnergyRegional;

assert(max(RelativeError) <= Tol, ...
    'Frame-wise energy preservation failed.');

fprintf('Test 3: Energy preservation -- PASS\n');



%% 4. Frame censoring and displacement array layout

% Introduce frames at and above the scrubbing threshold,
% together with nonfinite displacement values.
D = FD;

D(1:4,1) = [0.5;0.6;NaN;Inf];

D(5,2) = 0.5;

% Independently concatenate the expected retained frames.
Yc = [X{1}(5:end,:);X{2}([1:4,6:T],:)];

% Compute the expected Fourier coefficients.
Expected = Yc*U;

XHat = GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,D,Threshold);

Check(XHat,Expected,Tol);


% Verify equivalence between the two accepted
% displacement array layouts.
D3 = reshape(D,T,1,2);

XHat3 = GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,D3,Threshold);

assert(isequal(XHat,XHat3), ...
    'Displacement array layout mismatch.');


% Verify that an entirely censored acquisition is
% permitted when sufficient frames remain in the other.
DOne = FD;

DOne(:,2) = Inf;

XHatOne = GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,DOne,Threshold);

Check(XHatOne,X{1}*U,Tol);

fprintf('Test 4: Frame censoring and FD layout -- PASS\n');



%% 5. Nonfinite values in functional time courses

% Nonfinite values in censored frames must not influence
% the graph Fourier coefficients.
Z = X;

Z{1}(1,:) = NaN;

Z{1}(2,:) = Inf;

XHatInvalid = GSPTB_ComputeGraphFourierCoefficients( ...
    U,Z,D,Threshold);

assert(isequal(XHat,XHatInvalid), ...
    'Censored functional values influenced projection.');


% Nonfinite values in retained frames must be rejected.
Z = X;

Z{1}(10,1) = NaN;

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,Z,FD,Threshold), ...
    'Nonfinite functional values');

Z{1}(10,1) = Inf;

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,Z,FD,Threshold), ...
    'Nonfinite functional values');

fprintf('Test 5: Nonfinite functional values -- PASS\n');



%% 6. Numerical precision conventions

% Consider four acquisition precision configurations:
%
%   Mode 1: Double / double.
%   Mode 2: Single / single.
%   Mode 3: Single / double.
%   Mode 4: Double / single.
%
% Evaluate each configuration with both single- and
% double-precision harmonic matrices.
MaxPrecisionError = 0;

for BasisMode = 1:2

    if BasisMode == 1

        UBasis = U;

    else

        UBasis = single(U);
    end

    for Mode = 1:4

        Z = X;

        if Mode == 2 || Mode == 3

            Z{1} = single(Z{1});
        end

        if Mode == 2 || Mode == 4

            Z{2} = single(Z{2});
        end

        % Reproduce the original concatenation convention
        % before converting to double precision.
        YPrecision = [];

        for run = 1:2

            YPrecision = [YPrecision;Z{run}];
        end

        Expected = double(YPrecision)*double(UBasis);

        XHat = GSPTB_ComputeGraphFourierCoefficients( ...
            UBasis,Z,FD,Threshold);

        % The output must always be double precision.
        assert(isa(XHat,'double'), ...
            'Incorrect output precision.');

        % The original numerical convention must be
        % reproduced exactly.
        assert(isequal(XHat,Expected), ...
            'Numerical precision convention mismatch.');

        MaxPrecisionError = max(MaxPrecisionError, ...
            max(abs(XHat(:)-Expected(:))));
    end
end

fprintf('Test 6: Numerical precision -- PASS\n');



%% 7. Rejection of invalid inputs

% Insufficient number of retained frames.
DInvalid = ones(T,2);

DInvalid(1:2,1) = 0;

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,DInvalid,Threshold), ...
    'Insufficient frames after scrubbing');


% Nonsquare harmonic basis.
MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U(:,1:end-1),X,FD,Threshold),'');


% Nonfinite harmonic basis.
UInvalid = U;

UInvalid(1,1) = NaN;

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    UInvalid,X,FD,Threshold),'');


% Incorrect number of functional acquisitions.
MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,X(1),FD,Threshold),'');


% Incorrect number of functional regions.
Z = X;

Z{1} = Z{1}(:,1:end-1);

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,Z,FD,Threshold),'');


% Inconsistent functional and displacement dimensions.
Z = X;

Z{1} = Z{1}(1:end-1,:);

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,Z,FD,Threshold),'');


% Incorrect number of displacement acquisitions.
MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,zeros(T,3),Threshold),'FD must');


% Invalid scrubbing thresholds.
MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,FD,0),'');

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,FD,NaN),'');

MustFail(@() GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,FD,Inf),'');

fprintf('Test 7: Invalid inputs -- PASS\n');



%% 8. Original implementation and cache agreement

% Initialize comparison statistics.
NumSynthetic = 0;

MaxOriginalError = 0;

MaxCacheError = 0;

% Consider all four acquisition precision configurations.
for Mode = 1:4

    Z = X;

    if Mode == 2 || Mode == 3

        Z{1} = single(Z{1});
    end

    if Mode == 2 || Mode == 4

        Z{2} = single(Z{2});
    end

    % Evaluate both accepted displacement array layouts.
    for Layout = 1:2

        D = FD;

        D(1:4,1) = [0.5;0.6;NaN;Inf];

        D(5,2) = 0.5;

        if Layout == 2

            D = reshape(D,T,1,2);
        end

        % Compare both double-precision coefficients
        % and single-precision cached coefficients.
        [d,dc] = Compare(U,Z,D,Threshold);

        NumSynthetic = NumSynthetic+1;

        MaxOriginalError = max(MaxOriginalError,d);

        MaxCacheError = max(MaxCacheError,dc);
    end
end

fprintf('Test 8: Original and cache agreement -- PASS\n');

fprintf('Synthetic configurations: %d\n',NumSynthetic);

fprintf('Synthetic precision convention max error: %.9g\n', ...
    MaxPrecisionError);

fprintf('Synthetic original max error: %.9g\n', ...
    MaxOriginalError);

fprintf('Synthetic cache max error: %.9g\n', ...
    MaxCacheError);



%% 9. Empirical validation

if RunEmpirical


    %% 9.1. Data loading and configuration

    Cfg = GSPTB_Paper3Config();

    % Select ten approximately evenly spaced participant
    % positions from the complete HCP cohort.
    Cfg.Data.ToLoad = round(linspace(1,875,10));

    % Initialize the reference atlas configuration.
    [~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Load functional and structural data.
    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

    Threshold = Cfg.Data.ScrubbingThreshold;

    % Number of participant-session configurations.
    N = Data.NumSubjects*numel(Cfg.Tasks.Names);

    % Store maximum absolute differences:
    %
    %   Column 1: Double-precision Fourier coefficients.
    %   Column 2: Single-precision cached coefficients.
    Results = zeros(N,2);

    Row = 0;


    %% 9.2. Participant-wise validation

    for s = 1:Data.NumSubjects

        % Compute the participant-specific normalized
        % Laplacian and ordered harmonic basis.
        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        [U,~] = GSPTB_ComputeSortedHarmonics(L);

        % Repeat validation for both resting-state sessions.
        for session = 1:numel(Cfg.Tasks.Names)

            Name = ['X_',Cfg.Tasks.Names{session}];

            Z = Data.(Name){s};

            % Preserve the original displacement array layout.
            D = Data.FramewiseDisplacement( ...
                :,s,(session-1)*2+(1:2));

            Row = Row+1;

            [Results(Row,1),Results(Row,2)] = ...
                Compare(U,Z,D,Threshold);
        end

        fprintf('Participant %d/%d (HCP %d) -- PASS\n', ...
            s,Data.NumSubjects,Data.SubjectIndices(s));
    end


    %% 9.3. Empirical validation summary

    assert(Row == N, ...
        'Unexpected number of empirical configurations.');

    fprintf('\nEmpirical validation summary:\n');

    fprintf('Empirical configurations: %d\n',Row);

    fprintf('Exact Fourier coefficient matches: %d/%d\n', ...
        sum(Results(:,1) == 0),Row);

    fprintf('Exact cached coefficient matches: %d/%d\n', ...
        sum(Results(:,2) == 0),Row);

    fprintf('Empirical original max error: %.9g\n', ...
        max(Results(:,1)));

    fprintf('Empirical cache max error: %.9g\n', ...
        max(Results(:,2)));

    fprintf('Test 9: Empirical validation -- PASS\n');
end



%% 10. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Relative total energy error: %.9g\n', ...
    EnergyError);

fprintf('Maximum relative frame-wise energy error: %.9g\n', ...
    max(RelativeError));

if RunEmpirical

    fprintf('Tests passed: 9/9\n');

else

    fprintf('Synthetic tests passed: 8/8\n');

    fprintf('Empirical validation was not performed.\n');
end

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



%% Local functions

function [d,dc] = Compare(U,X,FD,Threshold)
% Compare - Compare revised and original Fourier
% coefficient computations.
%
% Description:
%   Requires exact agreement between the revised and
%   original implementations, both before and after
%   conversion to single precision for caching.
%
% Outputs:
%   d  - Maximum absolute Fourier coefficient difference.
%
%   dc - Maximum absolute cached coefficient difference.



    %% 1. Fourier coefficient comparison

    A = GSPTB_ComputeGraphFourierCoefficients( ...
        U,X,FD,Threshold);

    B = GSPTB_ComputeGraphFourierCoefficients_Original( ...
        U,X,FD,Threshold);

    % Require exact numerical reproducibility.
    assert(isequal(A,B), ...
        'Original Fourier coefficient mismatch.');

    d = max(abs(A(:)-B(:)));



    %% 2. Cached coefficient comparison

    % Reproduce the original single-precision caching
    % convention used in Layers 6 and 7.
    ACache = single(A);

    BCache = single(B);

    assert(all(isfinite(ACache(:))) && ...
        all(isfinite(BCache(:))), ...
        'Nonfinite cached Fourier coefficients.');

    assert(isequal(ACache,BCache), ...
        'Original cached coefficient mismatch.');

    dc = max(abs(double(ACache(:))-double(BCache(:))));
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