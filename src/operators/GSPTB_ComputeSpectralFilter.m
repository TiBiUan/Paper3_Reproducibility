function [h,Info] = GSPTB_ComputeSpectralFilter( ...
    Lambda,Method,Direction,Criterion,Target,PSD)
% GSPTB_ComputeSpectralFilter - Construct spectral
% filters with matched effective bandwidth.
%
% Syntax:
%   [h,Info] = GSPTB_ComputeSpectralFilter( ...
%       Lambda,Method,Direction,Criterion,Target)
%
%   [h,Info] = GSPTB_ComputeSpectralFilter( ...
%       Lambda,Method,Direction,Criterion,Target,PSD)
%
% Description:
%   Constructs rectangular, heat or regularized
%   spectral filters operating on an ascending
%   Laplacian eigenspectrum.
%
%   Filters can be matched according to their
%   effective harmonic count or their retained
%   proportion of spectral signal power.
%
% Inputs:
%   Lambda    - Vector of ascending Laplacian
%               eigenvalues (at least two).
%
%   Method    - Filtering family:
%               'rectangular', 'heat', 'regularized'.
%
%   Direction - Spectral filtering direction:
%               'low', 'high'.
%
%   Criterion - Bandwidth matching criterion:
%               'indices', 'power'.
%
%   Target    - Requested bandwidth.
%
%               For 'indices':
%               Effective harmonic count in [0,R].
%               Rectangular filters require integer
%               targets.
%
%               For 'power':
%               Retained spectral power fraction
%               in (0,1].
%
%   PSD       - Optional nonnegative spectral power
%               vector with R elements and finite,
%               strictly positive total power.
%
%               Required for power matching.
%               For index matching, it is used only
%               to compute the retained power.
%               Omit or supply [] if unavailable.
%
% Outputs:
%   h         - R-by-1 double-precision vector of
%               spectral filtering weights.
%
%   Info      - Structure containing:
%
%       Method        - Filtering family.
%       Direction     - Filtering direction.
%       Criterion     - Matching criterion.
%       Target        - Requested bandwidth.
%       Parameter     - Smooth filtering parameter.
%       EffectiveK    - Sum of squared weights.
%       RetainedPower - Retained power fraction,
%                       or NaN when PSD is absent
%                       (except for zero targets).
%
% Notes:
%   - Eigenvalues must be sorted in ascending order,
%     allowing numerical deviations up to 1e-10.
%   - Negative eigenvalues no smaller than -1e-8
%     are clipped to zero.
%   - Low-pass spectral distances are the Laplacian
%     eigenvalues themselves.
%   - High-pass distances are measured relative to
%     the maximum eigenvalue.
%   - Rectangular power matching selects the smallest
%     contiguous set from the retained spectral edge
%     whose cumulative power reaches the target.
%   - Smooth filters match the target by estimating
%     a nonnegative parameter using root finding.
%   - Distances <= 1e-12 are treated as zero when
%     determining the limiting smooth response.
%     Finite-parameter responses retain the original
%     spectral distances.
%   - A boundary tolerance of 1e-10 is used for
%     smooth filtering.
%   - A zero index target returns an all-zero filter
%     for every family as a special convention.
%     This is not generally the mathematical limit
%     of a smooth filter.
%   - Parameter is NaN for ordinary rectangular
%     filters, zero for smooth identity responses,
%     and Inf for limiting responses or zero targets.
%   - EffectiveK is the squared Frobenius norm of
%     the filtering operator for an orthonormal
%     harmonic basis, not necessarily its rank.



    %% 1. Input validation

    validateattributes(Lambda,{'numeric'}, ...
        {'vector','nonempty','real','finite'}, ...
        mfilename,'Lambda');

    Lambda = double(Lambda(:));

    R = numel(Lambda);

    assert(R >= 2, ...
        'At least two eigenvalues are required.');

    assert(all(diff(Lambda) >= -1e-10), ...
        'Eigenvalues must be sorted in ascending order.');

    assert(min(Lambda) >= -1e-8, ...
        'Expected nonnegative Laplacian eigenvalues.');

    % Clip numerically small negative eigenvalues.
    Lambda = max(Lambda,0);

    % Filtering configuration.
    Method = lower(char(Method));

    Direction = lower(char(Direction));

    Criterion = lower(char(Criterion));

    assert(isrow(Method) && ...
        ismember(Method,{'rectangular','heat','regularized'}), ...
        'Unknown filtering method.');

    assert(isrow(Direction) && ...
        ismember(Direction,{'low','high'}), ...
        'Unknown filtering direction.');

    assert(isrow(Criterion) && ...
        ismember(Criterion,{'indices','power'}), ...
        'Unknown bandwidth criterion.');

    % Optional spectral power distribution.
    if nargin < 6

        PSD = [];

    end

    if ~isempty(PSD)

        validateattributes(PSD,{'numeric'}, ...
            {'vector','real','finite','nonnegative', ...
            'numel',R},mfilename,'PSD');

        PSD = double(PSD(:));

        assert(isfinite(sum(PSD)) && sum(PSD) > 0, ...
            'Spectral power must have finite positive total power.');
    end



    %% 2. Bandwidth matching criterion

    if strcmp(Criterion,'power')

        assert(~isempty(PSD), ...
            'PSD required for power matching.');

        validateattributes(Target,{'numeric'}, ...
            {'scalar','real','finite','>',0,'<=',1}, ...
            mfilename,'Target');

        Weights = PSD/sum(PSD);

        Desired = Target;

    else

        validateattributes(Target,{'numeric'}, ...
            {'scalar','real','finite','>=',0,'<=',R}, ...
            mfilename,'Target');

        Weights = ones(R,1);

        Desired = Target;
    end



    %% 3. Special zero-bandwidth convention

    if strcmp(Criterion,'indices') && Target == 0

        h = zeros(R,1);

        Info = struct();

        Info.Method = Method;

        Info.Direction = Direction;

        Info.Criterion = Criterion;

        Info.Target = Target;

        Info.Parameter = Inf;

        Info.EffectiveK = 0;

        Info.RetainedPower = 0;

        return;
    end



    %% 4. Spectral distances

    if strcmp(Direction,'low')

        Distance = Lambda;

    else

        Distance = max(Lambda)-Lambda;
    end

    Distance = max(Distance,0);



    %% 5. Spectral filter construction

    switch Method

        case 'rectangular'

            % Order harmonics from the retained
            % spectral extremity.
            if strcmp(Direction,'low')

                Order = (1:R)';

            else

                Order = (R:-1:1)';
            end

            if strcmp(Criterion,'indices')

                assert(Target == round(Target), ...
                    'Rectangular index target must be integer.');

                N = round(Target);
            else

                % Select the first cumulative power
                % value reaching the requested target.
                CumPower = cumsum(Weights(Order));

                N = find(CumPower >= Desired,1,'first');

                % Protect against floating-point
                % accumulation errors near unity.
                if isempty(N)

                    N = R;
                end
            end

            h = zeros(R,1);

            h(Order(1:N)) = 1;

            Parameter = NaN;

        case {'heat','regularized'}

            % Objective weights.
            if strcmp(Criterion,'indices')

                ObjectiveWeights = ones(R,1);

            else

                ObjectiveWeights = Weights;
            end

            % Smooth spectral response.
            Response = @(p) ...
                localResponse(p,Distance,Method);

            % Effective weighted squared response.
            Effective = @(p) ...
                sum(ObjectiveWeights.*Response(p).^2);


            % Initial and limiting responses.
            Initial = Effective(0);

            ZeroMask = Distance <= 1e-12;

            Limit = sum(ObjectiveWeights(ZeroMask));

            TolBoundary = 1e-10;

            % Handle boundary targets.
            if abs(Desired-Initial) <= TolBoundary

                Parameter = 0;

                h = ones(R,1);

            elseif Desired < Limit-TolBoundary

                error('Target is below the minimum attainable bandwidth.');

            elseif abs(Desired-Limit) <= TolBoundary

                % Numerical limiting response.
                Parameter = Inf;

                h = double(ZeroMask);

            else

                % Identify an interval containing
                % the desired parameter.
                Upper = 1;

                while Effective(Upper) > Desired

                    Upper = Upper*2;

                    assert(Upper < 1e15, ...
                        'Could not bracket filter parameter.');
                end

                % Estimate the smooth parameter.
                Parameter = fzero( ...
                    @(p) Effective(p)-Desired,[0 Upper]);

                h = Response(Parameter);
            end
    end



    %% 6. Output information

    Info = struct();

    Info.Method = Method;

    Info.Direction = Direction;

    Info.Criterion = Criterion;

    Info.Target = Target;

    Info.Parameter = Parameter;

    Info.EffectiveK = sum(h.^2);

    if ~isempty(PSD)

        Info.RetainedPower = ...
            sum(h.^2.*PSD)/sum(PSD);

    else

        Info.RetainedPower = NaN;
    end
end



%% Local function - Smooth spectral response

function h = localResponse(p,Distance,Method)

    switch Method

        case 'heat'

            h = exp(-p*Distance);

        case 'regularized'

            h = 1./(1+p*Distance);
    end
end
