% Validate_ComputeNormalizedAUC
%
% Validate GSPTB_ComputeNormalizedAUC using analytical
% solutions, independent trapezoidal computations,
% historical Paper 3 integration conventions, and
% invalid input rejection.
%
% The validation does not require empirical data.
%
% DEPENDENCIES
%
%   GSPTB_ComputeNormalizedAUC
%
%   Base MATLAB.



%% 1. Initialization

clear;
clc;

Root = fileparts(fileparts(mfilename('fullpath')));

addpath(fullfile(Root,'src','statistics'));


PreviousRNG = rng;

RNGCleanup = onCleanup(@() rng(PreviousRNG));

rng(42,'twister');


ValidationTimer = tic;


TolDouble = 1e-12;

TolSingle = 1e-6;


NumTests = 12;

Passed = false(NumTests,1);


MaxAnalyticalError = 0;

MaxIndependentError = 0;

MaxHistoricalError = 0;

MaxAffineError = 0;

MaxSingleError = 0;


NumHistoricalComparisons = 0;

NumIndependentComparisons = 0;

NumInvalidCases = 0;


fprintf('Normalized AUC validation\n');

fprintf('=========================\n\n');



%% 2. Test 1: Constant curves

X = [0;0.1;0.3;0.8;1];

Constants = [-2,-0.1,0,0.1,2];

Y = repmat(Constants,numel(X),1);


AUC = GSPTB_ComputeNormalizedAUC(X,Y,1);


Error = AssertClose(AUC,Constants,TolDouble);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


Passed(1) = true;

fprintf('Test 1 passed: constant curves.\n');



%% 3. Test 2: Linear curves

X = [-2;-1.3;0.1;1.8;3];

Slopes = [-3,-0.5,0,0.5,3];

Intercepts = [2,-1,0,1,-2];


Y = X*Slopes + Intercepts;


Expected = Slopes*(X(1)+X(end))/2 + Intercepts;


AUC = GSPTB_ComputeNormalizedAUC(X,Y,1);


Error = AssertClose(AUC,Expected,TolDouble);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


Passed(2) = true;

fprintf('Test 2 passed: linear curves.\n');



%% 4. Test 3: Negative and signed areas

X = [0;1;2];

Y = [-3,-1,1;
     -2, 0,0;
     -1, 1,-1];


Expected = [-2,0,0];


AUC = GSPTB_ComputeNormalizedAUC(X,Y,1);


Error = AssertClose(AUC,Expected,TolDouble);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


assert(AUC(1) < 0, ...
    'Negative normalized area was not retained.');


Passed(3) = true;

fprintf('Test 3 passed: negative and signed areas.\n');



%% 5. Test 4: Nonuniform integration coordinates

X = [0;0.1;0.4;0.9;1];

Y = [0;1;0.5;-0.2;0.4];


% Independently computed trapezoidal contributions:
%
%   [0.0,0.1]:  0.050
%   [0.1,0.4]:  0.225
%   [0.4,0.9]:  0.075
%   [0.9,1.0]:  0.010
%
% Total normalized area: 0.360.


Expected = 0.36;


AUC = GSPTB_ComputeNormalizedAUC(X,Y,1);


Error = AssertClose(AUC,Expected,TolDouble);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


% Verify the minimal valid integration interval.

XTwo = [2;7];

YTwo = [-1;3];


AUCTwo = GSPTB_ComputeNormalizedAUC(XTwo,YTwo,1);


Error = AssertClose(AUCTwo,1,TolDouble);

MaxAnalyticalError = max(MaxAnalyticalError,Error);


Passed(4) = true;

fprintf('Test 4 passed: nonuniform coordinates.\n');



%% 6. Test 5: Row and column vector consistency

X = [0;0.2;0.4;0.7;1];

Y = randn(numel(X),1);


AUC1 = GSPTB_ComputeNormalizedAUC(X,Y,1);

AUC2 = GSPTB_ComputeNormalizedAUC(X',Y,1);

AUC3 = GSPTB_ComputeNormalizedAUC(X,Y',2);

AUC4 = GSPTB_ComputeNormalizedAUC(X',Y',2);


assert(isequal(AUC1,AUC2,AUC3,AUC4), ...
    'Row and column vector results differ.');


Passed(5) = true;

fprintf('Test 5 passed: vector orientation.\n');



%% 7. Test 6: Multidimensional array integration

X = [0;0.1;0.4;0.6;1];

Y = randn(5,7,4,2,2);


AUC = GSPTB_ComputeNormalizedAUC(X,Y,1);


assert(isequal(size(AUC),[1,7,4,2,2]), ...
    'Unexpected multidimensional output size.');


Expected = nan(1,7,4,2,2);


% Independently integrate every individual curve.

for i = 1:7
    for j = 1:4
        for k = 1:2
            for l = 1:2

                Curve = Y(:,i,j,k,l);

                Expected(1,i,j,k,l) = ...
                    IndependentAUC(X,Curve);
            end
        end
    end
end


Error = AssertClose(AUC,Expected,TolDouble);

MaxIndependentError = max(MaxIndependentError,Error);

NumIndependentComparisons = ...
    NumIndependentComparisons + numel(Expected);


% Move the integration dimension to dimension 3.

YPermuted = permute(Y,[2,3,1,4,5]);

ExpectedPermuted = permute(Expected,[2,3,1,4,5]);


AUCPermuted = GSPTB_ComputeNormalizedAUC( ...
    X,YPermuted,3);


assert(isequal(size(AUCPermuted),[7,4,1,2,2]), ...
    'Unexpected permuted output size.');


Error = AssertClose( ...
    AUCPermuted,ExpectedPermuted,TolDouble);

MaxIndependentError = max(MaxIndependentError,Error);

NumIndependentComparisons = ...
    NumIndependentComparisons + numel(ExpectedPermuted);


Passed(6) = true;

fprintf('Test 6 passed: multidimensional integration.\n');



%% 8. Test 7: Explicit and default dimensions

X = [0;0.2;0.4;0.7;1];


% Column-oriented curves.

Y = randn(5,8);

AUCExplicit = GSPTB_ComputeNormalizedAUC(X,Y,1);

AUCDefault = GSPTB_ComputeNormalizedAUC(X,Y);

AUCEmpty = GSPTB_ComputeNormalizedAUC(X,Y,[]);


assert(isequal(AUCExplicit,AUCDefault,AUCEmpty), ...
    'Default dimension differs from explicit dimension.');


% Row vector.

Y = randn(1,5);

AUCExplicit = GSPTB_ComputeNormalizedAUC(X,Y,2);

AUCDefault = GSPTB_ComputeNormalizedAUC(X,Y);


assert(isequal(AUCExplicit,AUCDefault), ...
    'Incorrect default dimension for row vector.');


% Leading singleton dimensions.

Y = randn(1,1,5,4);

AUCExplicit = GSPTB_ComputeNormalizedAUC(X,Y,3);

AUCDefault = GSPTB_ComputeNormalizedAUC(X,Y);

AUCEmpty = GSPTB_ComputeNormalizedAUC(X,Y,[]);


assert(isequal(AUCExplicit,AUCDefault,AUCEmpty), ...
    'Incorrect default dimension for multidimensional Y.');


assert(isequal(size(AUCDefault),[1,1,1,4]), ...
    'Unexpected output size with singleton dimensions.');


Passed(7) = true;

fprintf('Test 7 passed: integration dimensions.\n');



%% 9. Test 8: Numerical precision

X = [0;0.13;0.38;0.81;1];

YDouble = randn(5,100,4,2,2);

YSingle = single(YDouble);


% Double-precision historical expression.

ExpectedDouble = trapz(X,YDouble,1)/ ...
    (X(end)-X(1));

AUCDouble = GSPTB_ComputeNormalizedAUC( ...
    X,YDouble,1);


assert(isequal(AUCDouble,ExpectedDouble), ...
    'Double-precision historical results differ.');

assert(strcmp(class(AUCDouble),class(ExpectedDouble)), ...
    'Double-precision output class differs.');


NumHistoricalComparisons = ...
    NumHistoricalComparisons + numel(ExpectedDouble);


% Native single-precision historical expression.

ExpectedSingle = trapz(X,YSingle,1)/ ...
    (X(end)-X(1));

AUCSingle = GSPTB_ComputeNormalizedAUC( ...
    X,YSingle,1);


assert(isequal(AUCSingle,ExpectedSingle), ...
    'Single-precision historical results differ.');

assert(strcmp(class(AUCSingle),class(ExpectedSingle)), ...
    'Single-precision output class differs.');


NumHistoricalComparisons = ...
    NumHistoricalComparisons + numel(ExpectedSingle);


% Compare native precision with double precision.

Error = AssertClose( ...
    double(AUCSingle),AUCDouble,TolSingle);

MaxSingleError = max(MaxSingleError,Error);


% Verify the documented conversion of X to double.

XSingle = single(X);

XConverted = double(XSingle);


Expected = trapz(XConverted,YDouble,1)/ ...
    (XConverted(end)-XConverted(1));

AUC = GSPTB_ComputeNormalizedAUC( ...
    XSingle,YDouble,1);


assert(isequal(AUC,Expected), ...
    'Single-precision coordinate conversion differs.');


Passed(8) = true;

fprintf('Test 8 passed: numerical precision.\n');

fprintf('  Double output class: %s\n',class(AUCDouble));

fprintf('  Single-input output class: %s\n', ...
    class(AUCSingle));

fprintf('  Maximum single-double error: %.12g\n', ...
    MaxSingleError);



%% 10. Test 9: Affine coordinate invariance

X = [0;0.13;0.38;0.81;1];

Y = randn(5,100,4,2,2);


Reference = GSPTB_ComputeNormalizedAUC(X,Y,1);


ScaleFactors = [0.1,0.5,1,2,10];

Offsets = [-10,-1,0,1,10];


NumAffineCases = 0;


for a = ScaleFactors
    for b = Offsets

        XTransformed = a*X+b;


        AUC = GSPTB_ComputeNormalizedAUC( ...
            XTransformed,Y,1);


        Error = AssertClose(AUC,Reference,TolDouble);

        MaxAffineError = max(MaxAffineError,Error);


        NumAffineCases = NumAffineCases+1;
    end
end


Passed(9) = true;

fprintf('Test 9 passed: affine coordinate invariance.\n');

fprintf('  Affine transformations: %d\n', ...
    NumAffineCases);

fprintf('  Maximum absolute error: %.12g\n', ...
    MaxAffineError);



%% 11. Test 10: Nonfinite value propagation

X = [0;0.25;0.5;0.75;1];

Y = ones(5,7);


% Introduce distinct nonfinite configurations.

Y(1,2) = NaN;

Y(3,3) = NaN;

Y(5,4) = NaN;

Y(3,5) = Inf;

Y(3,6) = -Inf;

Y(2,7) = Inf;

Y(4,7) = -Inf;


Expected = trapz(X,Y,1)/(X(end)-X(1));


AUC = GSPTB_ComputeNormalizedAUC(X,Y,1);


assert(isequaln(AUC,Expected), ...
    'Nonfinite propagation differs from trapz.');


assert(AUC(1) == 1, ...
    'Finite curve was affected by nonfinite curves.');

assert(all(isnan(AUC(2:4))), ...
    'NaN values did not propagate.');

assert(isinf(AUC(5)) && AUC(5) > 0, ...
    'Positive infinity did not propagate.');

assert(isinf(AUC(6)) && AUC(6) < 0, ...
    'Negative infinity did not propagate.');

assert(isnan(AUC(7)), ...
    'Opposite infinities did not produce NaN.');


Passed(10) = true;

fprintf('Test 10 passed: nonfinite propagation.\n');



%% 12. Test 11: Paper 3 integration conventions


%% 12.1. Layer 1: Nominal spectral fractions

NominalFractions = (0.025:0.025:1)';

NumFractions = numel(NominalFractions);


NumRegions = [68,114,216,446,126,172,274,504];


for R = NumRegions

    KValues = max(round(NominalFractions*R),1);


    assert(KValues(end) == R, ...
        'Unexpected terminal spectral cutoff.');

    assert(all(diff(KValues) > 0), ...
        'Unexpected duplicate spectral cutoffs.');


    Y = randn(NumFractions,100,4,2,2);


    Expected = trapz(NominalFractions,Y,1)/ ...
        (NominalFractions(end)-NominalFractions(1));


    AUC = GSPTB_ComputeNormalizedAUC( ...
        NominalFractions,Y,1);


    assert(isequal(AUC,Expected), ...
        'Layer 1 historical integration differs.');


    Error = max(abs(AUC(:)-Expected(:)));

    MaxHistoricalError = max(MaxHistoricalError,Error);


    NumHistoricalComparisons = ...
        NumHistoricalComparisons + numel(Expected);
end


fprintf('  Layer 1 nominal grids: %d\n', ...
    numel(NumRegions));


%% 12.2. Layer 2: Native precision

R = 216;

KValues = unique([5:2:R,R]);

SpectralFractions = KValues(:)/R;

NumK = numel(KValues);


assert(NumK == 107, ...
    'Unexpected number of spectral cutoffs.');

assert(KValues(end)-KValues(end-1) == 1, ...
    'Unexpected terminal cutoff spacing.');


Y = single(randn(NumK,100,4,2,2,5));


Expected = trapz(SpectralFractions,Y,1)/ ...
    (SpectralFractions(end)-SpectralFractions(1));


AUC = GSPTB_ComputeNormalizedAUC( ...
    SpectralFractions,Y,1);


assert(isequal(AUC,Expected), ...
    'Layer 2 historical integration differs.');


Error = max(abs(double(AUC(:))-double(Expected(:))));

MaxHistoricalError = max(MaxHistoricalError,Error);


NumHistoricalComparisons = ...
    NumHistoricalComparisons + numel(Expected);


fprintf('  Layer 2 native-precision grid: PASS\n');


%% 12.3. Layers 3-5: Actual spectral fractions

% Population and shuffled harmonics, affinity graphs,
% and graph shift operators.

NumConditions = [5,24,7];


for C = NumConditions

    Y = double(single(randn(NumK,100,4,2,2,C)));


    Expected = trapz(SpectralFractions,Y,1)/ ...
        (SpectralFractions(end)-SpectralFractions(1));


    AUC = GSPTB_ComputeNormalizedAUC( ...
        SpectralFractions,Y,1);


    assert(isequal(AUC,Expected), ...
        'Layers 3-5 historical integration differs.');


    Error = max(abs(AUC(:)-Expected(:)));

    MaxHistoricalError = max(MaxHistoricalError,Error);


    NumHistoricalComparisons = ...
        NumHistoricalComparisons + numel(Expected);
end


fprintf('  Layers 3-5 actual spectral grids: PASS\n');


%% 12.4. Layer 6A: Filters and baseline

% Four weighted-filter configurations and one
% rectangular-filter baseline.

Y = double(single(randn(NumK,100,4,2,2,5)));


Expected = trapz(SpectralFractions,Y,1)/ ...
    (SpectralFractions(end)-SpectralFractions(1));


AUC = GSPTB_ComputeNormalizedAUC( ...
    SpectralFractions,Y,1);


assert(isequal(AUC,Expected), ...
    'Layer 6A historical integration differs.');


Error = max(abs(AUC(:)-Expected(:)));

MaxHistoricalError = max(MaxHistoricalError,Error);


NumHistoricalComparisons = ...
    NumHistoricalComparisons + numel(Expected);


fprintf('  Layer 6A filter integration: PASS\n');


%% 12.5. Layer 7: Selected integration intervals

Y = randn(NumK,100,4,2,2);


% Representative integration domains:
%
%   1. Complete spectral grid.
%   2. Exclusion of terminal cutoff.
%   3. Exclusion of initial cutoffs.
%   4. Restricted contiguous interval.
%   5. Minimal two-point interval.
%   6. Nonuniform subset of cutoffs.

IntegrationIndices = { ...
    1:NumK, ...
    1:NumK-1, ...
    6:NumK, ...
    6:NumK-5, ...
    NumK-1:NumK, ...
    unique([1:3:NumK,NumK])};


for i = 1:numel(IntegrationIndices)

    Indices = IntegrationIndices{i};


    XSelected = SpectralFractions(Indices);

    YSelected = Y(Indices,:,:,:,:);


    Expected = trapz(XSelected,YSelected,1)/ ...
        (XSelected(end)-XSelected(1));


    AUC = GSPTB_ComputeNormalizedAUC( ...
        XSelected,YSelected,1);


    assert(isequal(AUC,Expected), ...
        'Selected-interval integration differs.');


    Error = max(abs(AUC(:)-Expected(:)));

    MaxHistoricalError = max(MaxHistoricalError,Error);


    NumHistoricalComparisons = ...
        NumHistoricalComparisons + numel(Expected);
end


% Verify that terminal missingness is retained unless
% the calling script explicitly excludes that cutoff.

Y(end,:,:,:,:) = NaN;


AUCFull = GSPTB_ComputeNormalizedAUC( ...
    SpectralFractions,Y,1);


assert(all(isnan(AUCFull(:))), ...
    'Terminal NaN values were automatically omitted.');


XSelected = SpectralFractions(1:end-1);

YSelected = Y(1:end-1,:,:,:,:);


Expected = trapz(XSelected,YSelected,1)/ ...
    (XSelected(end)-XSelected(1));


AUC = GSPTB_ComputeNormalizedAUC( ...
    XSelected,YSelected,1);


assert(isequal(AUC,Expected), ...
    'Explicit terminal exclusion differs.');

assert(all(isfinite(AUC(:))), ...
    'Explicit terminal exclusion produced nonfinite AUC.');


NumHistoricalComparisons = ...
    NumHistoricalComparisons + numel(Expected);


fprintf('  Layer 7 selected integration domains: %d\n', ...
    numel(IntegrationIndices));


Passed(11) = true;

fprintf('Test 11 passed: Paper 3 integration grids.\n');



%% 13. Test 12: Invalid input rejection

X = [0;0.2;0.4;0.7;1];

Y = randn(5,4);


InvalidCases = {

    'Missing curve input', ...
    @() GSPTB_ComputeNormalizedAUC(X);

    'Empty coordinates', ...
    @() GSPTB_ComputeNormalizedAUC([],Y,1);

    'Single coordinate', ...
    @() GSPTB_ComputeNormalizedAUC(0,1,1);

    'Nonnumeric coordinates', ...
    @() GSPTB_ComputeNormalizedAUC('abc',Y,1);

    'Complex coordinates', ...
    @() GSPTB_ComputeNormalizedAUC(X+1i,Y,1);

    'Nonvector coordinates', ...
    @() GSPTB_ComputeNormalizedAUC(ones(2),Y,1);

    'NaN coordinate', ...
    @() GSPTB_ComputeNormalizedAUC( ...
        [0;0.2;NaN;0.7;1],Y,1);

    'Infinite coordinate', ...
    @() GSPTB_ComputeNormalizedAUC( ...
        [0;0.2;0.4;0.7;Inf],Y,1);

    'Duplicate coordinates', ...
    @() GSPTB_ComputeNormalizedAUC( ...
        [0;0.2;0.2;0.7;1],Y,1);

    'Decreasing coordinates', ...
    @() GSPTB_ComputeNormalizedAUC(flipud(X),Y,1);

    'Unsorted coordinates', ...
    @() GSPTB_ComputeNormalizedAUC( ...
        [0;0.4;0.2;0.7;1],Y,1);

    'Empty curve array', ...
    @() GSPTB_ComputeNormalizedAUC(X,[],1);

    'Complex curve array', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y+1i,1);

    'Integer curve array', ...
    @() GSPTB_ComputeNormalizedAUC(X,int32(Y),1);

    'Logical curve array', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y>0,1);

    'Nonnumeric curve array', ...
    @() GSPTB_ComputeNormalizedAUC(X,{'a'},1);

    'Coordinate-length mismatch', ...
    @() GSPTB_ComputeNormalizedAUC(X(1:4),Y,1);

    'Zero dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,0);

    'Negative dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,-1);

    'Noninteger dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,1.5);

    'Nonfinite dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,Inf);

    'NaN dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,NaN);

    'Nonscalar dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,[1,2]);

    'Nonnumeric dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,'a');

    'Complex dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,1+1i);

    'Dimension exceeds array dimensions', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,3);

    'Incorrect integration dimension', ...
    @() GSPTB_ComputeNormalizedAUC(X,Y,2);

    'Overflowing integration interval', ...
    @() GSPTB_ComputeNormalizedAUC( ...
        [-realmax;realmax],[1;1],1)

    };


for i = 1:size(InvalidCases,1)

    AssertRejected(InvalidCases{i,2}, ...
        InvalidCases{i,1});


    NumInvalidCases = NumInvalidCases+1;
end


Passed(12) = true;

fprintf('Test 12 passed: invalid input rejection.\n');

fprintf('  Rejected invalid cases: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));



%% 14. Global validation summary

TotalRuntime = toc(ValidationTimer);


fprintf('\n');

fprintf('Global validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);


fprintf('Independent scalar comparisons: %d\n', ...
    NumIndependentComparisons);

fprintf('Exact historical scalar comparisons: %d\n', ...
    NumHistoricalComparisons);

fprintf('Affine transformations: %d\n', ...
    NumAffineCases);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumInvalidCases,size(InvalidCases,1));


fprintf('\n');


fprintf('Maximum analytical error: %.12g\n', ...
    MaxAnalyticalError);

fprintf('Maximum independent error: %.12g\n', ...
    MaxIndependentError);

fprintf('Maximum historical error: %.12g\n', ...
    MaxHistoricalError);

fprintf('Maximum affine invariance error: %.12g\n', ...
    MaxAffineError);

fprintf('Maximum single-double error: %.12g\n', ...
    MaxSingleError);


fprintf('\n');

fprintf('Total validation time: %.4f seconds\n', ...
    TotalRuntime);


assert(all(Passed), ...
    'One or more validation tests failed.');


fprintf('\n');

fprintf('All normalized AUC validation tests passed.\n');


clear RNGCleanup;



%% Local functions

function AUC = IndependentAUC(X,Y)
% Independently compute a normalized trapezoidal
% integral using explicit scalar accumulation.

    X = double(X(:));

    Y = double(Y(:));


    Area = 0;


    for i = 1:numel(X)-1

        Width = X(i+1)-X(i);

        Height = (Y(i)+Y(i+1))/2;


        Area = Area+Width*Height;
    end


    AUC = Area/(X(end)-X(1));
end



function Error = AssertClose(Actual,Expected,Tolerance)
% Verify matching dimensions and finite numerical
% agreement within an absolute tolerance.

    assert(isequal(size(Actual),size(Expected)), ...
        'Comparison dimensions differ.');


    assert(all(isfinite(Actual(:))), ...
        'Actual values contain nonfinite entries.');

    assert(all(isfinite(Expected(:))), ...
        'Expected values contain nonfinite entries.');


    Error = max(abs( ...
        double(Actual(:))-double(Expected(:))));


    assert(Error <= Tolerance, ...
        'Maximum error %.12g exceeds tolerance %.12g.', ...
        Error,Tolerance);
end



function AssertRejected(FunctionHandle,Description)
% Verify that an invalid function call raises an error.

    Rejected = false;


    try

        FunctionHandle();

    catch ME

        Rejected = true;


        fprintf('  Rejected: %s\n',Description);

        fprintf('    %s\n',ME.message);
    end


    assert(Rejected, ...
        'Invalid input was not rejected: %s.', ...
        Description);
end