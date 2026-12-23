function PAdjusted = GSPTB_HolmCorrection(P)
% GSPTB_HolmCorrection
%
% Apply the Holm-Bonferroni multiple-comparison
% correction to a family of unadjusted p-values.
%
% SYNTAX
%
%   PAdjusted = GSPTB_HolmCorrection(P)
%
% DESCRIPTION
%
%   Adjusts a family of p-values using the Holm
%   step-down procedure.
%
%   The unadjusted p-values are first sorted in
%   ascending order. For a family of M hypotheses,
%   the adjusted sorted p-values are computed as:
%
%       PAdjustedSorted(i) = min(1,max( ...
%           (M-j+1)*PSorted(j), j = 1,...,i)).
%
%   The adjusted p-values are subsequently restored
%   to the original ordering and dimensions.
%
%   The Holm procedure controls the family-wise
%   error rate without requiring independence
%   between the individual hypothesis tests,
%   provided that the unadjusted p-values are valid.
%
% INPUTS
%
%   P
%       Real, finite, nonempty single- or double-
%       precision array of unadjusted p-values.
%
%       All values must lie in the closed interval
%       [0,1].
%
%       All elements of P are treated as belonging
%       to one multiple-comparison family.
%
% OUTPUTS
%
%   PAdjusted
%       Double-precision array of Holm-adjusted
%       p-values, with the same dimensions and
%       element ordering as P.
%
% NOTES
%
%   - The correction is applied jointly across all
%     elements of the input array.
%
%   - Separate comparison families must be supplied
%     through separate function calls.
%
%   - All computations are performed in double
%     precision.
%
%   - The adjusted p-values are monotonically
%     nondecreasing in the sorted unadjusted
%     p-value ordering.
%
%   - Tied unadjusted p-values receive identical
%     adjusted p-values.
%
%   - A singleton comparison family is supported
%     and returns its original p-value.
%
%   - Missing and nonfinite p-values are rejected.
%     Any handling of unavailable hypotheses must
%     be performed explicitly by the calling routine.
%
%   - No significance threshold is applied within
%     this function.
%
% DEPENDENCIES
%
%   Base MATLAB.
%
% SEE ALSO
%
%   GSPTB_CorrectedResampledTTest,
%   GSPTB_CompareCurves.



    %% 1. Input validation
    
    narginchk(1,1);
    
    validateattributes(P,{'single','double'}, ...
        {'real','finite','nonempty','>=',0,'<=',1}, ...
        mfilename,'P',1);
    
    
    
    %% 2. Input initialization
    
    OriginalSize = size(P);
    
    P = double(P(:));
    
    NumTests = numel(P);
    
    
    
    %% 3. Holm correction
    
    
    %% 3.1. Sort unadjusted p-values
    
    [PSorted,Order] = sort(P,'ascend');
    
    
    %% 3.2. Compute weighted p-values
    
    Weights = (NumTests:-1:1)';
    
    PWeighted = Weights.*PSorted;
    
    
    %% 3.3. Enforce monotonicity and probability bounds
    
    PAdjustedSorted = min(1,cummax(PWeighted));
    
    
    %% 3.4. Restore original hypothesis ordering
    
    PAdjusted = zeros(NumTests,1);
    
    PAdjusted(Order) = PAdjustedSorted;
    
    
    
    %% 4. Restore original array dimensions
    
    PAdjusted = reshape(PAdjusted,OriginalSize);
end