function AUC = GSPTB_ComputeNormalizedAUC(X,Y,Dim)
% GSPTB_ComputeNormalizedAUC
%
% Compute the normalized area under one or multiple curves
% using trapezoidal integration.
%
% SYNTAX
%
%   AUC = GSPTB_ComputeNormalizedAUC(X,Y)
%   AUC = GSPTB_ComputeNormalizedAUC(X,Y,Dim)
%
% DESCRIPTION
%
%   Integrates Y with respect to X along dimension Dim
%   using the trapezoidal rule, and normalizes the
%   resulting integral by the width of the integration
%   interval:
%
%       AUC = trapz(X,Y,Dim)/(X(end)-X(1)).
%
%   Nonuniformly spaced integration coordinates are
%   supported.
%
%   The normalized area retains the units of Y and can
%   be interpreted as the average curve value over the
%   specified integration interval.
%
% INPUTS
%
%   X
%       Real, finite, strictly increasing numeric vector
%       containing at least two integration coordinates.
%
%   Y
%       Real single- or double-precision array containing
%       the curves to integrate.
%
%       The size of Y along dimension Dim must equal
%       the number of elements in X.
%
%   Dim
%       Positive integer specifying the integration
%       dimension.
%
%       If omitted or empty, integration is performed
%       along the first nonsingleton dimension of Y.
%
% OUTPUTS
%
%   AUC
%       Normalized area under each curve. The integration
%       dimension is reduced to singleton size, while
%       the remaining dimensions are preserved.
%
% NOTES
%
%   - Integration coordinates need not be uniformly
%     spaced or restricted to the interval [0,1].
%
%   - Negative curve values are retained. The function
%     computes signed rather than absolute areas.
%
%   - Missing and nonfinite curve values are not removed
%     or replaced. They propagate according to MATLAB's
%     standard trapezoidal integration behavior.
%
%   - No interpolation, extrapolation, or automatic
%     exclusion of spectral cutoffs is performed.
%
%   - The numerical precision of Y is not explicitly
%     changed before integration.
%
%   - Comparisons between curves should generally use
%     identical integration intervals.
%
% DEPENDENCIES
%
%   Base MATLAB.
%
% SEE ALSO
%
%   trapz, cumtrapz.



    %% 1. Input validation
    
    narginchk(2,3);
    
    validateattributes(X,{'numeric'}, ...
        {'real','vector','finite','nonempty'}, ...
        mfilename,'X',1);
    
    validateattributes(Y,{'single','double'}, ...
        {'real','nonempty'}, ...
        mfilename,'Y',2);
    
    assert(numel(X) >= 2, ...
        'At least two integration coordinates are required.');
    
    X = double(X(:));
    
    assert(all(diff(X) > 0), ...
        'Integration coordinates must be strictly increasing.');
    
    if nargin < 3 || isempty(Dim)
    
        Dim = find(size(Y) > 1,1,'first');
    
        if isempty(Dim)
            Dim = 1;
        end
    end
    
    validateattributes(Dim,{'numeric'}, ...
        {'real','scalar','finite','integer','positive'}, ...
        mfilename,'Dim',3);
    
    assert(Dim <= ndims(Y), ...
        'Integration dimension exceeds array dimensions.');
    
    assert(size(Y,Dim) == numel(X), ...
        'Integration coordinates and curve dimensions differ.');
    
    
    
    %% 2. Integration interval
    
    SpectralRange = X(end)-X(1);
    
    assert(isfinite(SpectralRange) && SpectralRange > 0, ...
        'Integration interval must be finite and positive.');
    
    
    
    %% 3. Normalized trapezoidal integration
    
    AUC = trapz(X,Y,Dim)/SpectralRange;

end