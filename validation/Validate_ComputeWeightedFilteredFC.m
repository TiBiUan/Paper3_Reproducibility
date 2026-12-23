%% Validation of GSPTB_ComputeWeightedFilteredFC
%
% Purpose:
%   Validate weighted spectral filtering, centered harmonic
%   energy estimation and functional connectivity computation.
%
% Required inputs:
%   None (synthetic data).
%
% Generated outputs:
%   Numerical validation summaries.
%
% Manuscript correspondence:
%   Layer 6 - Spectral filtering.
%
% Validation scope:
%   1. Explicit filtering operator equivalence.
%   2. Identity filtering.
%   3. Rectangular filtering.
%   4. Centered spectral energy and Parseval's identity.
%   5. Retained energy transmission.
%   6. FC scaling invariance.
%   7. Scrubbing and degenerate cases.
%   8. Exact agreement with the original implementation.
%   9. Input validation.



%% 1. Initialization

Root = '/Users/bolton/Desktop/Paper3_Reproducibility';

addpath(genpath(fullfile(Root,'src')));

PreviousRNG = rng;

rng(42,'twister');

R = 216;

T = 300;

Threshold = 0.5;

Tolerance = 1e-10;

% Synthetic orthonormal harmonic basis.
[U,~] = qr(randn(R),0);

% Synthetic functional acquisitions.
X = {
    randn(T,R)
    randn(T,R)
    };

% Introduce different temporal means across runs.
X{1} = X{1} + randn(1,R);
X{2} = X{2} + randn(1,R);

% Synthetic framewise displacement.
FD = 0.1*rand(T,2);

FD(1:10,1) = Threshold;
FD(11:20,1) = Threshold+0.1;
FD(1:5,2) = NaN;
FD(6:10,2) = Inf;

% Independently concatenate retained frames.
Keep1 = isfinite(FD(:,1)) & FD(:,1) < Threshold;
Keep2 = isfinite(FD(:,2)) & FD(:,2) < Threshold;

XClean = [
    X{1}(Keep1,:);
    X{2}(Keep2,:)
    ];

TClean = size(XClean,1);

% Smooth, nonconstant spectral filter.
h = exp(-linspace(0,4,R)).';

% Reference harmonic time courses.
XHat = XClean*U;

XCentered = XClean-mean(XClean,1);

XHatCentered = XHat-mean(XHat,1);

fprintf('Synthetic validation:\n');

fprintf('Regions: %d\n',R);

fprintf('Frames before scrubbing: %d\n',2*T);

fprintf('Frames after scrubbing: %d\n\n',TClean);



%% Test 1 - Explicit filtering operator equivalence

[FC,PSD] = GSPTB_ComputeWeightedFilteredFC( ...
    U,X,FD,h,Threshold);

% Explicit regional filtering operator.
F = U*diag(h)*U';

XFilteredExplicit = XClean*F;

FCExplicit = localComputeFC(XFilteredExplicit);

ErrorExplicitFC = max(abs(FC-FCExplicit),[],'all');

assert(ErrorExplicitFC < Tolerance, ...
    'Explicit filtering operator equivalence failed.');

fprintf('Test 1 passed: Explicit operator equivalence.\n');



%% Test 2 - Identity filtering

[FCIdentity,PSDIdentity] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,ones(R,1),Threshold);

FCConventional = localComputeFC(XClean);

ErrorIdentityFC = max(abs( ...
    FCIdentity-FCConventional),[],'all');

assert(ErrorIdentityFC < Tolerance, ...
    'Identity filtering failed.');

assert(isequal(PSD,PSDIdentity), ...
    'PSD must be independent of spectral filtering.');

fprintf('Test 2 passed: Identity filtering.\n');



%% Test 3 - Rectangular filtering

KValues = unique([5:2:R,R]);

NumK = numel(KValues);

ErrorRectangularFC = zeros(NumK,2);

for k = 1:NumK

    K = KValues(k);

    for direction = 1:2

        if direction == 1

            Indices = 1:K;

        else

            Indices = R-K+1:R;
        end

        hRectangular = zeros(R,1);

        hRectangular(Indices) = 1;

        [FCWeighted,PSDCurrent] = ...
            GSPTB_ComputeWeightedFilteredFC( ...
                U,X,FD,hRectangular,Threshold);

        % Direct harmonic selection.
        XFilteredDirect = ...
            XHat(:,Indices)*U(:,Indices)';

        FCDirect = localComputeFC(XFilteredDirect);

        ErrorRectangularFC(k,direction) = ...
            max(abs(FCWeighted-FCDirect),[],'all');

        assert(isequal(PSD,PSDCurrent), ...
            'PSD changed with rectangular filtering.');
    end
end

assert(max(ErrorRectangularFC,[],'all') < Tolerance, ...
    'Rectangular filtering equivalence failed.');

fprintf('Test 3 passed: Rectangular filtering.\n');



%% Test 4 - Centered spectral energy

% Variance-based reference.
PSDVariance = (TClean-1)*var(XHat,0,1)';

ErrorPSDVariance = norm(PSD-PSDVariance)/ ...
    norm(PSDVariance);

% Parseval's identity for temporally centered data.
RegionalEnergy = norm(XCentered,'fro')^2;

SpectralEnergy = sum(PSD);

ErrorParseval = abs(RegionalEnergy-SpectralEnergy)/ ...
    RegionalEnergy;

% Temporal centering and spectral projection commute.
ErrorCentering = norm( ...
    XHatCentered-XCentered*U,'fro')/ ...
    norm(XHatCentered,'fro');

assert(ErrorPSDVariance < Tolerance);

assert(ErrorParseval < Tolerance);

assert(ErrorCentering < Tolerance);

fprintf('Test 4 passed: Centered spectral energy.\n');



%% Test 5 - Retained energy transmission

% Include several distinct spectral responses.
Filters = {
    ones(R,1)
    zeros(R,1)
    0.5*ones(R,1)
    exp(-linspace(0,4,R)).'
    exp(-linspace(4,0,R)).'
    1./(1+linspace(0,4,R)).'
    1./(1+linspace(4,0,R)).'
    rand(R,1)
    };

NumFilters = numel(Filters);

ErrorRetainedPower = zeros(NumFilters,1);

ErrorOperatorEnergy = zeros(NumFilters,1);

PredictedPower = zeros(NumFilters,1);

MeasuredPower = zeros(NumFilters,1);

for f = 1:NumFilters

    hCurrent = Filters{f};

    [~,PSDCurrent] = ...
        GSPTB_ComputeWeightedFilteredFC( ...
            U,X,FD,hCurrent,Threshold);

    % Predicted retained energy fraction.
    PredictedPower(f) = ...
        sum(PSDCurrent.*hCurrent.^2)/sum(PSDCurrent);

    % Explicitly reconstruct filtered regional signals.
    XFiltered = (XHat.*hCurrent.')*U';

    XFilteredCentered = ...
        XFiltered-mean(XFiltered,1);

    % Measured retained energy fraction.
    MeasuredPower(f) = ...
        norm(XFilteredCentered,'fro')^2/RegionalEnergy;

    ErrorRetainedPower(f) = abs( ...
        PredictedPower(f)-MeasuredPower(f));

    % Operator-based interpretation of effective K.
    FCurrent = U*diag(hCurrent)*U';

    EffectiveK = sum(hCurrent.^2);

    ErrorOperatorEnergy(f) = abs( ...
        norm(FCurrent,'fro')^2-EffectiveK)/ ...
        max(EffectiveK,1);
end

assert(max(ErrorRetainedPower) < Tolerance);

assert(max(ErrorOperatorEnergy) < Tolerance);

fprintf('Test 5 passed: Retained energy transmission.\n');



%% Test 6 - FC scaling invariance

% Uniform positive scaling of a filter changes the
% transmitted energy but not Pearson correlations.
ScaleFactors = [0.01,0.1,0.25,0.5,0.9,1];

ErrorScalingFC = zeros(numel(ScaleFactors),1);

ErrorScalingPower = zeros(numel(ScaleFactors),1);

ReferencePower = sum(PSD.*h.^2)/sum(PSD);

for i = 1:numel(ScaleFactors)

    c = ScaleFactors(i);

    hScaled = c*h;

    [FCScaled,PSDScaled] = ...
        GSPTB_ComputeWeightedFilteredFC( ...
            U,X,FD,hScaled,Threshold);

    ErrorScalingFC(i) = ...
        max(abs(FCScaled-FC),[],'all');

    assert(isequal(PSD,PSDScaled));

    % Independently measure the energy after scaling.
    XFilteredScaled = (XHat.*hScaled.')*U';

    XFilteredScaled = XFilteredScaled- ...
        mean(XFilteredScaled,1);

    PowerScaled = ...
        norm(XFilteredScaled,'fro')^2/RegionalEnergy;

    ErrorScalingPower(i) = abs( ...
        PowerScaled-c^2*ReferencePower);
end

assert(max(ErrorScalingFC) < Tolerance);

assert(max(ErrorScalingPower) < Tolerance);

fprintf('Test 6 passed: FC scaling invariance.\n');



%% Test 7 - Scrubbing and degenerate cases

% 7A. Nonfinite values in censored frames.
XCorrupted = X;

XCorrupted{1}(~Keep1,:) = NaN;

XCorrupted{2}(~Keep2,:) = Inf;

[FCCorrupted,PSDCorrupted] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        U,XCorrupted,FD,h,Threshold);

assert(isequal(FC,FCCorrupted));

assert(isequal(PSD,PSDCorrupted));


% 7B. Explicitly remove censored frames.
%
% The two runs contain different numbers of retained
% frames. Pad the shorter run with censored frames.

XRun1 = X{1}(Keep1,:);

XRun2 = X{2}(Keep2,:);

N1 = size(XRun1,1);

N2 = size(XRun2,1);

NMax = max(N1,N2);

XExplicit = {
    [XRun1;zeros(NMax-N1,R)]
    [XRun2;zeros(NMax-N2,R)]
    };

FDExplicit = Inf(NMax,2);

FDExplicit(1:N1,1) = 0;

FDExplicit(1:N2,2) = 0;

[FCExplicitScrubbing,PSDExplicitScrubbing] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        U,XExplicit,FDExplicit,h,Threshold);

assert(isequal(FC,FCExplicitScrubbing));

assert(isequal(PSD,PSDExplicitScrubbing));


% 7C. Entirely censored first run.
FDOneRun = FD;

FDOneRun(:,1) = Inf;

[FCOneRun,PSDOneRun] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FDOneRun,h,Threshold);

XHatOneRun = XRun2*U;

XFilteredOneRun = (XHatOneRun.*h.')*U';

FCOneRunReference = localComputeFC(XFilteredOneRun);

PSDOneRunReference = sum( ...
    (XHatOneRun-mean(XHatOneRun,1)).^2,1)';

assert(isequal(FCOneRun,FCOneRunReference));

assert(isequal(PSDOneRun,PSDOneRunReference));


% 7D. All-zero filter.
[FCZero,PSDZero] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,zeros(R,1),Threshold);

assert(isequal(FCZero,zeros(R)));

assert(isequal(PSDZero,PSD));


% 7E. Constant regional time courses.
%
% Use an identity basis to avoid small numerical
% residuals from spectral reconstruction.

XConstant = X;

XConstant{1}(:,1) = 0;

XConstant{2}(:,1) = 0;

XConstant{1}(:,2) = 2;

XConstant{2}(:,2) = 2;

[FCConstant,PSDConstant] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        eye(R),XConstant,FD,ones(R,1),Threshold);

assert(all(FCConstant(1:2,:) == 0,'all'));

assert(all(FCConstant(:,1:2) == 0,'all'));

assert(all(PSDConstant(1:2) == 0));

assert(all(isfinite(FCConstant),'all'));


% 7F. Exactly three retained frames.
FDThree = Inf(T,2);

FDThree(1:2,1) = 0;

FDThree(1,2) = 0;

[FCThree,PSDThree] = ...
    GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FDThree,h,Threshold);

assert(all(isfinite(FCThree),'all'));

assert(all(isfinite(PSDThree)));

fprintf('Test 7 passed: Scrubbing and degenerate cases.\n');



%% Test 8 - Exact agreement with original implementation

% Evaluate both single- and double-precision functional
% inputs and harmonic bases, together with different
% spectral filter configurations.

PrecisionNames = {'single','double'};

NumExact = 0;

NumComparisons = 0;

MaxOriginalFCDifference = 0;

MaxOriginalPSDDifference = 0;

for pX = 1:2

    XCurrent = cellfun( ...
        @(x) cast(x,PrecisionNames{pX}), ...
        X,'UniformOutput',false);

    for pU = 1:2

        UCurrent = cast(U,PrecisionNames{pU});

        for f = 1:NumFilters

            hCurrent = Filters{f};

            [FCOriginal,PSDOriginal] = ...
                localOriginalWeightedFC( ...
                    UCurrent,XCurrent,FD, ...
                    hCurrent,Threshold);

            [FCRevised,PSDRevised] = ...
                GSPTB_ComputeWeightedFilteredFC( ...
                    UCurrent,XCurrent,FD, ...
                    hCurrent,Threshold);

            NumComparisons = NumComparisons+1;

            IsExact = ...
                isequaln(FCOriginal,FCRevised) && ...
                isequaln(PSDOriginal,PSDRevised);

            NumExact = NumExact+IsExact;

            MaxOriginalFCDifference = max( ...
                MaxOriginalFCDifference, ...
                max(abs(FCOriginal-FCRevised),[],'all'));

            MaxOriginalPSDDifference = max( ...
                MaxOriginalPSDDifference, ...
                max(abs(PSDOriginal-PSDRevised)));

            assert(IsExact, ...
                'Original and revised outputs differ.');
        end
    end
end

fprintf('Test 8 passed: Original implementation agreement.\n');

fprintf('Exact comparisons: %d/%d\n', ...
    NumExact,NumComparisons);



%% Test 9 - Input validation

UBad = U;
UBad(1,1) = NaN;

XBadSize = X;
XBadSize{1} = XBadSize{1}(:,1:R-1);

XBadLength = X;
XBadLength{1} = XBadLength{1}(1:end-1,:);

XBadFinite = X;
XBadFinite{1}(21,1) = NaN;

XBadComplex = X;
XBadComplex{1}(21,1) = 1i;

XZero = {
    zeros(T,R)
    zeros(T,R)
    };

XOverflow = {
    1e200*X{1}
    1e200*X{2}
    };

FDTooFew = Inf(T,2);
FDTooFew(1:2,1) = 0;

InvalidCases = {
    'Nonsquare U', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U(:,1:R-1),X,FD,h,Threshold)

    'Nonfinite U', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        UBad,X,FD,h,Threshold)

    'Complex U', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U+1i,X,FD,h,Threshold)

    'Empty U', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        [],X,FD,h,Threshold)

    'Noncell X', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X{1},FD,h,Threshold)

    'Incorrect number of runs', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X(1),FD,h,Threshold)

    'Incorrect regional dimension', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,XBadSize,FD,h,Threshold)

    'Incorrect temporal dimension', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,XBadLength,FD,h,Threshold)

    'Nonfinite retained data', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,XBadFinite,FD,h,Threshold)

    'Complex functional data', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,XBadComplex,FD,h,Threshold)

    'Incorrect FD columns', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD(:,1),h,Threshold)

    'Incorrect FD rows', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD(1:end-1,:),h,Threshold)

    'Complex FD', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD+1i,h,Threshold)

    'Incorrect filter length', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h(1:end-1),Threshold)

    'Nonvector filter', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,reshape(h,12,18),Threshold)

    'Negative filter coefficient', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,-h,Threshold)

    'Filter coefficient above one', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h+1,Threshold)

    'Nonfinite filter coefficient', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,NaN(R,1),Threshold)

    'Complex filter coefficient', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h+1i,Threshold)

    'Zero threshold', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h,0)

    'Negative threshold', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h,-1)

    'Nonfinite threshold', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h,Inf)

    'Nonscalar threshold', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,h,[0.5,0.6])

    'Insufficient retained frames', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FDTooFew,h,Threshold)

    'Zero unfiltered energy', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,XZero,FD,h,Threshold)

    'Nonfinite spectral energy', ...
    @() GSPTB_ComputeWeightedFilteredFC( ...
        U,XOverflow,FD,h,Threshold)
    };

NumInvalid = size(InvalidCases,1);

NumRejected = 0;

for i = 1:NumInvalid

    Rejected = false;

    try

        InvalidCases{i,2}();

    catch

        Rejected = true;
    end

    assert(Rejected, ...
        'Invalid input was accepted: %s', ...
        InvalidCases{i,1});

    NumRejected = NumRejected+Rejected;
end

fprintf('Test 9 passed: Input validation.\n');

fprintf('Invalid cases rejected: %d/%d\n', ...
    NumRejected,NumInvalid);



%% 2. Global numerical summary

Metric = [
    "Explicit filtering operator FC"
    "Identity filtering FC"
    "Rectangular filtering FC"
    "PSD-variance correspondence"
    "Parseval identity"
    "Temporal centering equivalence"
    "Retained energy transmission"
    "Operator energy equivalence"
    "FC scaling invariance"
    "Retained energy scaling"
    "Original implementation FC"
    "Original implementation PSD"
    ];

MaximumError = [
    ErrorExplicitFC
    ErrorIdentityFC
    max(ErrorRectangularFC,[],'all')
    ErrorPSDVariance
    ErrorParseval
    ErrorCentering
    max(ErrorRetainedPower)
    max(ErrorOperatorEnergy)
    max(ErrorScalingFC)
    max(ErrorScalingPower)
    MaxOriginalFCDifference
    MaxOriginalPSDDifference
    ];

Summary = table(Metric,MaximumError);

disp(Summary);

fprintf('\nRetained energy characterization:\n');

FilterName = [
    "Identity"
    "Zero"
    "Uniform attenuation"
    "Heat low-pass"
    "Heat high-pass"
    "Regularized low-pass"
    "Regularized high-pass"
    "Random weights"
    ];

EffectiveK = cellfun(@(h) sum(h.^2),Filters);

EnergySummary = table( ...
    FilterName,EffectiveK,EffectiveK/R, ...
    PredictedPower,MeasuredPower,ErrorRetainedPower, ...
    'VariableNames',{ ...
        'Filter','EffectiveK','UniformReferencePower', ...
        'PredictedPower','MeasuredPower','AbsoluteError'});

disp(EnergySummary);

fprintf('\nAll nine synthetic validation tests passed.\n');

rng(PreviousRNG);


%% Local function - Reference FC computation

function FC = localComputeFC(X)

    FC = corr(X);

    ZeroVar = std(X,0,1) < eps;

    FC(ZeroVar,:) = 0;
    FC(:,ZeroVar) = 0;
end


%% Local function - Original implementation

function [FC,PSD] = localOriginalWeightedFC( ...
    U,X,FD,h,Threshold)

    R = size(U,1);

    assert(size(U,2) == R);
    assert(numel(X) == 2);
    assert(numel(h) == R);

    h = double(h(:));

    assert(all(isfinite(h)) && all(h >= 0) && all(h <= 1), ...
        'Invalid spectral filter coefficients.');

    XClean = [];

    for run = 1:2

        assert(size(X{run},2) == R);
        assert(size(X{run},1) == size(FD,1));

        Keep = isfinite(FD(:,run)) & FD(:,run) < Threshold;

        XClean = [XClean; X{run}(Keep,:)];
    end

    assert(size(XClean,1) >= 3, ...
        'Insufficient frames after scrubbing.');

    XHat = double(XClean) * double(U);

    XHatCentered = XHat - mean(XHat,1);

    PSD = sum(XHatCentered.^2,1)';

    assert(all(isfinite(PSD)) && all(PSD >= 0) && sum(PSD) > 0, ...
        'Invalid spectral power.');

    XFiltered = (XHat .* h.') * double(U)';

    FC = corr(XFiltered);

    ZeroVar = std(XFiltered,0,1) < eps;

    FC(ZeroVar,:) = 0;
    FC(:,ZeroVar) = 0;
end
