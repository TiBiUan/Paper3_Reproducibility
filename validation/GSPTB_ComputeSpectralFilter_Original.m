function [h,Info] = GSPTB_ComputeSpectralFilter_Original( ...
    Lambda,Method,Direction,Criterion,Target,PSD)

    % Constructs spectral filters with matched effective bandwidth.
    %
    % Lambda: ascending Laplacian eigenvalues, R x 1
    % Method: 'rectangular', 'heat', 'regularized'
    % Direction: 'low', 'high'
    % Criterion: 'indices', 'power'
    % Target:
    %   indices -> effective number of harmonics
    %   power   -> fraction of retained spectral power in (0,1]
    % PSD: R x 1 nonnegative spectral power (required for 'power')
    %
    % Outputs:
    % h: spectral weights, R x 1
    % Info: filter parameters and achieved bandwidth
    
    % Lambda contains the eigenvalues
    Lambda = double(Lambda(:));
    
    % Number of brain regions
    R = numel(Lambda);
    
    Method = lower(char(Method));
    Direction = lower(char(Direction));
    Criterion = lower(char(Criterion));
    
    assert(R >= 2 && all(isfinite(Lambda)), ...
        'Invalid eigenvalue spectrum.');
    
    assert(all(diff(Lambda) >= -1e-10), ...
        'Eigenvalues must be sorted in ascending order.');
    
    assert(min(Lambda) >= -1e-8, ...
        'Expected nonnegative Laplacian eigenvalues.');
    
    % Makes sure numerically slightly negative eigenvalues are set to 0
    Lambda = max(Lambda,0);
    
    assert(ismember(Method,{'rectangular','heat','regularized'}), ...
        'Unknown filtering method.');
    
    assert(ismember(Direction,{'low','high'}), ...
        'Unknown filtering direction.');
    
    assert(ismember(Criterion,{'indices','power'}), ...
        'Unknown bandwidth criterion.');
    
    if strcmp(Criterion,'power')
        assert(nargin >= 6 && ~isempty(PSD), ...
            'PSD required for power matching.');
    
        PSD = double(PSD(:));
    
        assert(numel(PSD) == R && ...
            all(isfinite(PSD)) && ...
            all(PSD >= 0) && sum(PSD) > 0, ...
            'Invalid spectral power.');
    
        assert(isscalar(Target) && isfinite(Target) && ...
            Target > 0 && Target <= 1, ...
            'Power target must be in (0,1].');
    
        % Fraction of PSD at each index
        Weights = PSD/sum(PSD);
        Desired = Target;
    else
        assert(isscalar(Target) && isfinite(Target) && ...
            Target >= 0 && Target <= R, ...
            'Index target must be between 1 and R.');
    
        Weights = ones(R,1);
        Desired = Target;
    end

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
    
    % Spectral distance from the retained edge
    if strcmp(Direction,'low')
        Distance = Lambda;
    else
        Distance = max(Lambda)-Lambda;
    end
    
    Distance = max(Distance,0);
    
    switch Method
    
        % Rectangular filtering
        case 'rectangular'
    
            if strcmp(Direction,'low')
                Order = (1:R)';
            else
                Order = (R:-1:1)';
            end
    
            if strcmp(Criterion,'indices')
    
                % Makes sure that the target required is an integer (how many
                % indices to includes)
                assert(Target == round(Target), ...
                    'Rectangular index target must be integer.');
                N = round(Target);
    
            else
    
                % If we consider a PSD-based target criterion, we compute
                % cumulative power, and we pick the index for which we first 
                % exceed the desired fraction
                CumPower = cumsum(Weights(Order));
                N = find(CumPower >= Desired,1,'first');
            end
    
            % We fill in h with the results
            h = zeros(R,1);
            h(Order(1:N)) = 1;
    
            Parameter = NaN;
    
        % Else, we generate smooth filters
        case {'heat','regularized'}
    
            if strcmp(Criterion,'indices')
                ObjectiveWeights = ones(R,1);
            else
                ObjectiveWeights = Weights;
            end
    
            % We define the function that we want to use to generate our
            % filtering coefficients
            Response = @(p) localResponse(p,Distance,Method);
    
            % Effective weighted sum of squared coefficients
            Effective = @(p) sum(ObjectiveWeights.*Response(p).^2);
    
            % We first consider what it gives when p = 0; h = 1 essentially
            Initial = Effective(0);
            
            ZeroMask = Distance <= 1e-12;
            Limit = sum(ObjectiveWeights(ZeroMask));
            
            TolBoundary = 1e-10;
            
            if abs(Desired-Initial) <= TolBoundary
            
                Parameter = 0;
                h = ones(R,1);
            
            elseif Desired < Limit-TolBoundary
            
                error('Target is below the minimum attainable bandwidth.');
            
            elseif abs(Desired-Limit) <= TolBoundary
            
                % Exact limiting response as p approaches infinity
                Parameter = Inf;
                h = double(ZeroMask);
            
            else
            
                Upper = 1;
            
                while Effective(Upper) > Desired
                    Upper = Upper*2;
            
                    assert(Upper < 1e15, ...
                        'Could not bracket filter parameter.');
                end
            
                Parameter = fzero(@(p) Effective(p)-Desired,[0 Upper]);
                h = Response(Parameter);
            
            end
    end
    
    Info = struct();
    Info.Method = Method;
    Info.Direction = Direction;
    Info.Criterion = Criterion;
    Info.Target = Target;
    Info.Parameter = Parameter;
    Info.EffectiveK = sum(h.^2);
    
    if nargin >= 6 && ~isempty(PSD)
        PSD = double(PSD(:));
        Info.RetainedPower = sum(h.^2.*PSD)/sum(PSD);
    else
        Info.RetainedPower = NaN;
    end
end
    
% This function finds the h value linked to specific parameter p and
% Distance values
function h = localResponse(p,Distance,Method)
    
    switch Method
        case 'heat'
            h = exp(-p*Distance);
        case 'regularized'
            h = 1./(1+p*Distance);
    end
end
