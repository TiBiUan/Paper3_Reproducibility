%% Validation of GSPTB_ComputeSpectralFilter
%
% Purpose:
%   Validate rectangular and smooth spectral filtering,
%   effective bandwidth matching, parameter estimation,
%   numerical boundary behavior, and input validation.
%
% Required inputs:
%   None. All tests use analytical or synthetic data.
%
% Manuscript correspondence:
%   Layer 6 - Spectral filtering.



%% 1. Initialization

Tolerance = 1e-10;

Methods = {'rectangular','heat','regularized'};

SmoothMethods = {'heat','regularized'};

Directions = {'low','high'};

Criteria = {'indices','power'};

Lambda = [0;0.1;0.3;0.6;1;1.5];

PSD = [6;5;4;3;2;1];

R = numel(Lambda);

PreviousRNG = rng;

RestoreRNG = onCleanup(@() rng(PreviousRNG));

rng(42,'twister');



%% Test 1 - Analytical rectangular filters

for K = 1:R

    [h_Low,Info_Low] = GSPTB_ComputeSpectralFilter( ...
        Lambda,'rectangular','low','indices',K,PSD);

    [h_High,Info_High] = GSPTB_ComputeSpectralFilter( ...
        Lambda,'rectangular','high','indices',K,PSD);

    ExpectedLow = double((1:R).' <= K);

    ExpectedHigh = double((1:R).' > R-K);

    assert(isequal(h_Low,ExpectedLow));

    assert(isequal(h_High,ExpectedHigh));

    assert(Info_Low.EffectiveK == K);

    assert(Info_High.EffectiveK == K);

    assert(isnan(Info_Low.Parameter));

    assert(isnan(Info_High.Parameter));

    assert(abs(Info_Low.RetainedPower - ...
        sum(PSD(1:K))/sum(PSD)) < Tolerance);

    assert(abs(Info_High.RetainedPower - ...
        sum(PSD(R-K+1:R))/sum(PSD)) < Tolerance);
end

% Rectangular power matching.
[h,Info] = GSPTB_ComputeSpectralFilter( ...
    Lambda,'rectangular','low','power',0.5,PSD);

assert(isequal(h,[1;1;0;0;0;0]));

assert(Info.EffectiveK == 2);

assert(abs(Info.RetainedPower-11/21) < Tolerance);

% The first four high-frequency harmonics retain
% only 10/21 of the power, so five are required.
[h,Info] = GSPTB_ComputeSpectralFilter( ...
    Lambda,'rectangular','high','power',0.5,PSD);

assert(isequal(h,[0;1;1;1;1;1]));

assert(Info.EffectiveK == 5);

assert(abs(Info.RetainedPower-15/21) < Tolerance);

disp('Test 1 passed: analytical rectangular filters.');



%% Test 2 - Recovery of known smooth filter parameters

KnownParameters = [0.01,0.1,1,5,20,100];

NumCases = numel(SmoothMethods)*numel(Directions)* ...
    numel(Criteria)*numel(KnownParameters);

ParameterError = nan(NumCases,1);

ResponseError = nan(NumCases,1);

BandwidthError = nan(NumCases,1);

Counter = 0;

for m = 1:numel(SmoothMethods)

    Method = SmoothMethods{m};

    for d = 1:numel(Directions)

        Direction = Directions{d};

        if strcmp(Direction,'low')

            Distance = Lambda;

        else

            Distance = max(Lambda)-Lambda;
        end

        for p = KnownParameters

            switch Method

                case 'heat'

                    h_Reference = exp(-p*Distance);

                case 'regularized'

                    h_Reference = 1./(1+p*Distance);
            end

            for c = 1:numel(Criteria)

                Criterion = Criteria{c};

                if strcmp(Criterion,'indices')

                    Target = sum(h_Reference.^2);

                else

                    Target = sum( ...
                        PSD.*h_Reference.^2)/sum(PSD);
                end

                % Extremely narrow responses can fall
                % inside the numerical boundary tolerance.
                if strcmp(Criterion,'indices')

                    Limit = nnz(Distance <= 1e-12);

                else

                    Limit = sum( ...
                        PSD(Distance <= 1e-12))/sum(PSD);
                end

                if abs(Target-Limit) <= 1e-10

                    continue
                end

                [h,Info] = GSPTB_ComputeSpectralFilter( ...
                    Lambda,Method,Direction, ...
                    Criterion,Target,PSD);

                Counter = Counter+1;

                ParameterError(Counter) = ...
                    abs(Info.Parameter-p)/max(1,p);

                ResponseError(Counter) = ...
                    max(abs(h-h_Reference));

                if strcmp(Criterion,'indices')

                    Achieved = Info.EffectiveK;

                else

                    Achieved = Info.RetainedPower;
                end

                BandwidthError(Counter) = ...
                    abs(Achieved-Target);

                assert(isfinite(Info.Parameter));

                assert(Info.Parameter > 0);
            end
        end
    end
end

ParameterError = ParameterError(1:Counter);

ResponseError = ResponseError(1:Counter);

BandwidthError = BandwidthError(1:Counter);

% Parameter recovery becomes less well conditioned
% as the response approaches its limiting bandwidth.
assert(all(ParameterError < 1e-6));

assert(all(ResponseError < Tolerance));

assert(all(BandwidthError < Tolerance));

fprintf('Test 2 passed: %d known-parameter configurations.\n', ...
    Counter);

fprintf('Maximum relative parameter error: %.16g\n', ...
    max(ParameterError));

fprintf('Maximum response error: %.16g\n', ...
    max(ResponseError));

fprintf('Maximum bandwidth error: %.16g\n', ...
    max(BandwidthError));



%% Test 3 - Boundary responses

for m = 1:numel(Methods)

    Method = Methods{m};

    for d = 1:numel(Directions)

        Direction = Directions{d};

        % Zero-bandwidth convention.
        [h,Info] = GSPTB_ComputeSpectralFilter( ...
            Lambda,Method,Direction,'indices',0);

        assert(isequal(h,zeros(R,1)));

        assert(Info.EffectiveK == 0);

        assert(Info.RetainedPower == 0);

        assert(isinf(Info.Parameter));


        % Full-spectrum index matching.
        [h,Info] = GSPTB_ComputeSpectralFilter( ...
            Lambda,Method,Direction,'indices',R,PSD);

        assert(isequal(h,ones(R,1)));

        assert(Info.EffectiveK == R);

        assert(Info.RetainedPower == 1);

        if ~strcmp(Method,'rectangular')

            assert(Info.Parameter == 0);
        end


        % Full-spectrum power matching with
        % strictly positive spectral power.
        [h,Info] = GSPTB_ComputeSpectralFilter( ...
            Lambda,Method,Direction,'power',1,PSD);

        assert(isequal(h,ones(R,1)));

        assert(Info.RetainedPower == 1);
    end
end

% Full power does not necessarily require every
% harmonic when some spectral powers are zero.
PSD_Zero = [1;2;0;0;0;0];

[h,Info] = GSPTB_ComputeSpectralFilter( ...
    Lambda,'rectangular','low','power',1,PSD_Zero);

assert(isequal(h,[1;1;0;0;0;0]));

assert(Info.RetainedPower == 1);

disp('Test 3 passed: boundary responses.');



%% Test 4 - Degenerate and nearly degenerate spectra

Lambda_Degenerate = [0;0;0.2;0.5;1;1];

PSD_Degenerate = [3;2;1;4;2;1];

for m = 1:numel(SmoothMethods)

    Method = SmoothMethods{m};

    for d = 1:numel(Directions)

        Direction = Directions{d};

        if strcmp(Direction,'low')

            ExpectedLimit = [1;1;0;0;0;0];

        else

            ExpectedLimit = [0;0;0;0;1;1];
        end

        % Minimum effective harmonic count.
        [h,Info] = GSPTB_ComputeSpectralFilter( ...
            Lambda_Degenerate,Method,Direction, ...
            'indices',2,PSD_Degenerate);

        assert(isequal(h,ExpectedLimit));

        assert(isinf(Info.Parameter));

        assert(Info.EffectiveK == 2);


        % Minimum attainable retained power.
        MinimumPower = sum( ...
            PSD_Degenerate.*ExpectedLimit) / ...
            sum(PSD_Degenerate);

        [h,Info] = GSPTB_ComputeSpectralFilter( ...
            Lambda_Degenerate,Method,Direction, ...
            'power',MinimumPower,PSD_Degenerate);

        assert(isequal(h,ExpectedLimit));

        assert(isinf(Info.Parameter));

        assert(abs(Info.RetainedPower-MinimumPower) ...
            < Tolerance);


        % Unattainable positive index target.
        ErrorDetected = false;

        try

            GSPTB_ComputeSpectralFilter( ...
                Lambda_Degenerate,Method,Direction, ...
                'indices',1);

        catch ME

            ErrorDetected = contains(ME.message, ...
                'minimum attainable bandwidth');
        end

        assert(ErrorDetected);


        % Unattainable positive power target.
        ErrorDetected = false;

        try

            GSPTB_ComputeSpectralFilter( ...
                Lambda_Degenerate,Method,Direction, ...
                'power',MinimumPower/2,PSD_Degenerate);

        catch ME

            ErrorDetected = contains(ME.message, ...
                'minimum attainable bandwidth');
        end

        assert(ErrorDetected);
    end
end

% Numerical zero-distance convention.
Lambda_NearZero = [0;5e-13;0.2;0.5;1;1.5];

for m = 1:numel(SmoothMethods)

    [h,Info] = GSPTB_ComputeSpectralFilter( ...
        Lambda_NearZero,SmoothMethods{m}, ...
        'low','indices',2);

    assert(isequal(h,[1;1;0;0;0;0]));

    assert(isinf(Info.Parameter));
end

% Fully degenerate spectrum.
for m = 1:numel(SmoothMethods)

    [h,Info] = GSPTB_ComputeSpectralFilter( ...
        zeros(R,1),SmoothMethods{m}, ...
        'low','indices',R);

    assert(isequal(h,ones(R,1)));

    assert(Info.Parameter == 0);
end

disp('Test 4 passed: degenerate spectral responses.');



%% Test 5 - Scaling invariance

PSDScales = [1e-6,0.1,10,1e6];

EigenvalueScales = [0.01,0.1,10,100];

MaxPSDScalingError = 0;

MaxEigenvalueScalingError = 0;

MaxParameterScalingError = 0;

for m = 1:numel(SmoothMethods)

    Method = SmoothMethods{m};

    for d = 1:numel(Directions)

        Direction = Directions{d};

        for c = 1:numel(Criteria)

            Criterion = Criteria{c};

            if strcmp(Criterion,'indices')

                Target = 3.5;

            else

                Target = 0.8;
            end

            [h_Reference,Info_Reference] = ...
                GSPTB_ComputeSpectralFilter( ...
                    Lambda,Method,Direction, ...
                    Criterion,Target,PSD);

            % PSD scaling should preserve the
            % response and retained power fraction.
            for Scale = PSDScales

                [h,Info] = GSPTB_ComputeSpectralFilter( ...
                    Lambda,Method,Direction, ...
                    Criterion,Target,Scale*PSD);

                MaxPSDScalingError = max( ...
                    MaxPSDScalingError, ...
                    max(abs(h-h_Reference)));

                assert(abs(Info.RetainedPower - ...
                    Info_Reference.RetainedPower) ...
                    < Tolerance);
            end

            % Eigenvalue scaling should be offset
            % by inverse parameter scaling.
            for Scale = EigenvalueScales

                [h,Info] = GSPTB_ComputeSpectralFilter( ...
                    Scale*Lambda,Method,Direction, ...
                    Criterion,Target,PSD);

                MaxEigenvalueScalingError = max( ...
                    MaxEigenvalueScalingError, ...
                    max(abs(h-h_Reference)));

                ParameterDifference = abs( ...
                    Scale*Info.Parameter - ...
                    Info_Reference.Parameter) / ...
                    max(1,Info_Reference.Parameter);

                MaxParameterScalingError = max( ...
                    MaxParameterScalingError, ...
                    ParameterDifference);
            end
        end
    end
end

assert(MaxPSDScalingError < Tolerance);

assert(MaxEigenvalueScalingError < Tolerance);

assert(MaxParameterScalingError < Tolerance);

disp('Test 5 passed: scaling invariance.');



%% Test 6 - Optional PSD and numerical input conventions

[h1,Info1] = GSPTB_ComputeSpectralFilter( ...
    Lambda,'heat','low','indices',3);

[h2,Info2] = GSPTB_ComputeSpectralFilter( ...
    Lambda,'heat','low','indices',3,[]);

[h3,Info3] = GSPTB_ComputeSpectralFilter( ...
    Lambda,'heat','low','indices',3,PSD);

assert(isequal(h1,h2));

assert(isequal(h1,h3));

assert(isequaln(Info1,Info2));

assert(isnan(Info1.RetainedPower));

assert(isfinite(Info3.RetainedPower));

% Row-vector and column-vector inputs.
[h4,Info4] = GSPTB_ComputeSpectralFilter( ...
    Lambda.','heat','low','indices',3,PSD.');

assert(isequal(h3,h4));

assert(isequaln(Info3,Info4));

% Single-precision inputs are converted to double.
[h5,Info5] = GSPTB_ComputeSpectralFilter( ...
    single(Lambda),'heat','low','indices',3,single(PSD));

[h6,Info6] = GSPTB_ComputeSpectralFilter( ...
    double(single(Lambda)),'heat','low','indices',3, ...
    double(single(PSD)));

assert(isa(h5,'double'));

assert(isequal(h5,h6));

assert(isequaln(Info5,Info6));

% Numerical clipping of negative eigenvalues.
Lambda_Negative = Lambda;

Lambda_Negative(1) = -1e-9;

[h7,Info7] = GSPTB_ComputeSpectralFilter( ...
    Lambda_Negative,'heat','low','indices',3,PSD);

assert(isequal(h3,h7));

assert(isequaln(Info3,Info7));

disp('Test 6 passed: optional PSD and numerical conventions.');



%% Test 7 - Synthetic reference-resolution comparisons

R_Reference = 216;

KValues = unique([5:2:R_Reference,R_Reference]);

NumRealizations = 10;

NumExactMatches = 0;

NumConfigurations = 0;

NumFallbackCases = 0;

MaxFilterDifference = 0;

MaxIndexError = 0;

MaxPowerError = 0;

MaxRectangularOvershoot = 0;

for realization = 1:NumRealizations

    Lambda_Current = [0;sort(1.5*rand(R_Reference-1,1))];

    PSD_Current = double(single(exp( ...
        randn(R_Reference,1)-2*Lambda_Current)));

    TotalPower = sum(PSD_Current);

    for K = KValues

        for d = 1:numel(Directions)

            Direction = Directions{d};

            if strcmp(Direction,'low')

                Order = (1:R_Reference).';

            else

                Order = (R_Reference:-1:1).';
            end

            % Match the original rectangular power.
            TargetPower = sum( ...
                PSD_Current(Order(1:K)))/TotalPower;

            for m = 1:numel(Methods)

                Method = Methods{m};

                for c = 1:numel(Criteria)

                    Criterion = Criteria{c};

                    if strcmp(Criterion,'indices')

                        Target = K;

                    else

                        Target = TargetPower;
                    end

                    [h,Info] = GSPTB_ComputeSpectralFilter( ...
                        Lambda_Current,Method,Direction, ...
                        Criterion,Target,PSD_Current);

                    [h_Original,Info_Original] = ...
                        GSPTB_ComputeSpectralFilter_Original( ...
                            Lambda_Current,Method,Direction, ...
                            Criterion,Target,PSD_Current);

                    NumConfigurations = NumConfigurations+1;

                    assert(isequal(size(h),[R_Reference,1]));

                    assert(isa(h,'double'));

                    assert(all(isfinite(h)));

                    assert(all(h >= 0 & h <= 1));

                    assert(isequal(fieldnames(Info), ...
                        fieldnames(Info_Original)));

                    % Spectral monotonicity.
                    assert(all(diff(h(Order)) <= Tolerance));

                    % Identify the explicitly permitted
                    % rectangular accumulation fallback.
                    IsFallback = false;

                    if strcmp(Method,'rectangular') && ...
                            strcmp(Criterion,'power')

                        CumPower = cumsum( ...
                            PSD_Current(Order)/TotalPower);

                        IsFallback = isempty(find( ...
                            CumPower >= Target,1,'first'));
                    end

                    if IsFallback

                        assert(isequal(h,ones(R_Reference,1)));

                        NumFallbackCases = NumFallbackCases+1;

                    else

                        assert(isequal(h,h_Original));

                        assert(isequaln(Info,Info_Original));

                        NumExactMatches = NumExactMatches+1;
                    end

                    MaxFilterDifference = max( ...
                        MaxFilterDifference, ...
                        max(abs(h-h_Original)));

                    % Evaluate bandwidth calibration.
                    if strcmp(Criterion,'indices')

                        Error = abs(Info.EffectiveK-Target);

                        MaxIndexError = max(MaxIndexError,Error);

                        assert(Error < Tolerance);

                    elseif strcmp(Method,'rectangular')

                        Overshoot = Info.RetainedPower-Target;

                        assert(Overshoot >= -Tolerance);

                        MaxRectangularOvershoot = max( ...
                            MaxRectangularOvershoot,Overshoot);

                        % Minimality of selected interval.
                        N = nnz(h);

                        if N > 1

                            PreviousPower = sum( ...
                                PSD_Current(Order(1:N-1))) / ...
                                TotalPower;

                            assert(PreviousPower < ...
                                Target+Tolerance);
                        end

                    else

                        Error = abs(Info.RetainedPower-Target);

                        MaxPowerError = max(MaxPowerError,Error);

                        assert(Error < Tolerance);
                    end
                end
            end
        end
    end
end

assert(NumExactMatches+NumFallbackCases == ...
    NumConfigurations);

fprintf('\nSynthetic reference-resolution comparison:\n');

fprintf('Configurations: %d\n',NumConfigurations);

fprintf('Exact matches: %d\n',NumExactMatches);

fprintf('Rectangular numerical fallback cases: %d\n', ...
    NumFallbackCases);

fprintf('Maximum filter difference: %.16g\n', ...
    MaxFilterDifference);

fprintf('Maximum index matching error: %.16g\n', ...
    MaxIndexError);

fprintf('Maximum smooth power matching error: %.16g\n', ...
    MaxPowerError);

fprintf('Maximum rectangular power overshoot: %.16g\n', ...
    MaxRectangularOvershoot);

disp('Test 7 passed: synthetic reference-resolution comparisons.');



%% Test 8 - Invalid inputs

InvalidInputs = {
    [],'heat','low','indices',3,PSD;
    0,'heat','low','indices',3,PSD;
    [0;NaN],'heat','low','indices',1,[];
    [0;Inf],'heat','low','indices',1,[];
    [0;1+1i],'heat','low','indices',1,[];
    [0;0.5;0.2],'heat','low','indices',2,[];
    [-0.01;1],'heat','low','indices',1,[];
    reshape(1:6,2,3),'heat','low','indices',3,PSD;
    Lambda,'unknown','low','indices',3,PSD;
    Lambda,'heat','unknown','indices',3,PSD;
    Lambda,'heat','low','unknown',3,PSD;
    Lambda,'heat','low','indices',-1,PSD;
    Lambda,'heat','low','indices',R+1,PSD;
    Lambda,'heat','low','indices',NaN,PSD;
    Lambda,'heat','low','indices',Inf,PSD;
    Lambda,'heat','low','indices',[2,3],PSD;
    Lambda,'heat','low','indices',2+1i,PSD;
    Lambda,'rectangular','low','indices',2.5,PSD;
    Lambda,'heat','low','power',0,PSD;
    Lambda,'heat','low','power',1.1,PSD;
    Lambda,'heat','low','power',0.8,[];
    Lambda,'heat','low','power',0.8,zeros(R,1);
    Lambda,'heat','low','power',0.8,-PSD;
    Lambda,'heat','low','power',0.8,PSD(1:end-1);
    Lambda,'heat','low','power',0.8,[NaN;PSD(2:end)];
    Lambda,'heat','low','power',0.8,[Inf;PSD(2:end)];
    Lambda,'heat','low','power',0.8,PSD+1i;
    Lambda,'heat','low','indices',3,0;
    Lambda,'heat','low','indices',3,zeros(R,1);
    Lambda,'heat','low','indices',3,-PSD;
    Lambda,'heat','low','indices',3,PSD(1:end-1);
    Lambda,'heat','low','indices',3,reshape(PSD,2,3);
    Lambda,'heat','low','indices',3,realmax*ones(R,1)
    };

NumInvalid = size(InvalidInputs,1);

for c = 1:NumInvalid

    ErrorDetected = false;

    try

        GSPTB_ComputeSpectralFilter(InvalidInputs{c,:});

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected, ...
        'Invalid configuration %d was not rejected.',c);
end

fprintf('Test 8 passed: %d/%d invalid inputs rejected.\n', ...
    NumInvalid,NumInvalid);



%% 9. Numerical summary

MetricNames = {
    'Known parameter recovery'
    'Known spectral response'
    'Known bandwidth recovery'
    'PSD scaling invariance'
    'Eigenvalue scaling invariance'
    'Inverse parameter scaling'
    'Synthetic index matching'
    'Synthetic smooth power matching'
    'Rectangular power overshoot'
    };

MaximumErrors = [
    max(ParameterError)
    max(ResponseError)
    max(BandwidthError)
    MaxPSDScalingError
    MaxEigenvalueScalingError
    MaxParameterScalingError
    MaxIndexError
    MaxPowerError
    MaxRectangularOvershoot
    ];

NumericalSummary = table( ...
    string(MetricNames),MaximumErrors, ...
    'VariableNames',{'Metric','MaximumError'});

disp(NumericalSummary);

clear RestoreRNG

disp('All synthetic spectral filter validation tests passed.');
