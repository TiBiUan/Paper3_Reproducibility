function Consistency = Paper3_ComputeCurveConsistency( ...
    X,Curve_REST1,Curve_REST2)
% Paper3_ComputeCurveConsistency
%
% Characterize descriptive agreement between
% session-specific mean predictive performance
% curves.
%
% SYNTAX
%
%   Consistency = Paper3_ComputeCurveConsistency( ...
%       X,Curve_REST1,Curve_REST2)
%
% DESCRIPTION
%
%   Computes Spearman correlation, Pearson
%   correlation, mean absolute difference, and
%   signed mean difference between two mean
%   predictive performance curves evaluated
%   over identical spectral coordinates.
%
%   These measures characterize cross-session
%   agreement descriptively. No statistical
%   significance tests are performed.
%
% INPUTS
%
%   X
%       Vector of spectral coordinates.
%
%       Coordinates must be finite and strictly
%       increasing, with at least two elements.
%
%   Curve_REST1
%       Mean predictive performance curve for
%       REST1, supplied as a finite real vector.
%
%   Curve_REST2
%       Mean predictive performance curve for
%       REST2, supplied as a finite real vector.
%
%       Both curves must contain one value per
%       spectral coordinate.
%
% OUTPUTS
%
%   Consistency
%       Scalar structure containing:
%
%       X
%           Spectral coordinates, stored as a
%           double-precision column vector.
%
%       NumCutoffs
%           Number of included spectral cutoffs.
%
%       SpearmanRho
%           Spearman rank correlation between
%           the two performance curves.
%
%       PearsonR
%           Pearson correlation between the
%           two performance curves.
%
%       MeanAbsoluteDifference
%           Arithmetic mean of the absolute
%           differences between the curves.
%
%       BiasREST2MinusREST1
%           Arithmetic mean of the signed
%           REST2 minus REST1 differences.
%
% NOTES
%
%   - Input curves must already have been averaged
%     across the relevant outer partitions.
%
%   - Input precision is preserved during the
%     computation of agreement measures.
%
%   - Both curves must have the same numerical
%     class: single or double.
%
%   - Output agreement measures are stored as
%     double-precision scalars.
%
%   - Row and column vector orientations are
%     treated equivalently.
%
%   - Spectral coordinates identify the included
%     support but do not weight the descriptive
%     agreement measures.
%
%   - Constant curves yield undefined Pearson
%     and Spearman correlations, returned as NaN.
%     Absolute and signed differences remain
%     defined.
%
%   - Nonfinite input values are rejected.
%     Any restriction of spectral support must
%     be performed explicitly by the caller.
%
%   - Cross-session agreement does not constitute
%     independent-cohort replication because
%     REST1 and REST2 share participants.
%
% DEPENDENCIES
%
%   Statistics and Machine Learning Toolbox:
%       corr
%
% SEE ALSO
%
%   Paper3_ComputeContrastStatistics,
%   Paper3_ComputeCrossSessionFindings,
%   GSPTB_ComputeNormalizedAUC.



    %% 1. Input validation
    
    narginchk(3,3);
    
    validateattributes(X,{'numeric'}, ...
        {'real','finite','vector','nonempty'});
    
    validateattributes(Curve_REST1, ...
        {'single','double'}, ...
        {'real','finite','vector','nonempty'});
    
    validateattributes(Curve_REST2, ...
        {'single','double'}, ...
        {'real','finite','vector','nonempty'});
    
    assert(strcmp(class(Curve_REST1), ...
        class(Curve_REST2)), ...
        'Performance curves must have the same class.');
    
    
    
    %% 2. Standardize vector orientations
    
    X = double(X(:));
    
    Curve_REST1 = Curve_REST1(:);
    
    Curve_REST2 = Curve_REST2(:);
    
    NumCutoffs = numel(X);
    
    assert(NumCutoffs >= 2, ...
        'At least two spectral cutoffs are required.');
    
    assert(all(diff(X) > 0), ...
        'Spectral coordinates must be strictly increasing.');
    
    assert(numel(Curve_REST1) == NumCutoffs && ...
        numel(Curve_REST2) == NumCutoffs, ...
        'Performance curves must match spectral support.');
    
    
    
    %% 3. Compute cross-session correlations
    
    % Correlations are undefined if either curve
    % is constant across the spectral support.
    
    IsConstant_REST1 = all( ...
        Curve_REST1 == Curve_REST1(1));
    
    IsConstant_REST2 = all( ...
        Curve_REST2 == Curve_REST2(1));
    
    if IsConstant_REST1 || IsConstant_REST2
    
        SpearmanRho = NaN;
    
        PearsonR = NaN;
    
    else
    
        SpearmanRho = corr( ...
            Curve_REST1,Curve_REST2, ...
            'Type','Spearman');
    
        PearsonR = corr( ...
            Curve_REST1,Curve_REST2, ...
            'Type','Pearson');
    end
    
    
    
    %% 4. Compute cross-session differences
    
    Difference = Curve_REST2-Curve_REST1;
    
    assert(all(isfinite(Difference)), ...
        'Nonfinite cross-session differences.');
    
    MeanAbsoluteDifference = mean(abs(Difference));
    
    BiasREST2MinusREST1 = mean(Difference);
    
    assert(isfinite(MeanAbsoluteDifference) && ...
        isfinite(BiasREST2MinusREST1), ...
        'Nonfinite cross-session difference summaries.');
    
    
    
    %% 5. Assemble output structure
    
    Consistency = struct();
    
    Consistency.X = X;
    
    Consistency.NumCutoffs = NumCutoffs;
    
    Consistency.SpearmanRho = double(SpearmanRho);
    
    Consistency.PearsonR = double(PearsonR);
    
    Consistency.MeanAbsoluteDifference = ...
        double(MeanAbsoluteDifference);
    
    Consistency.BiasREST2MinusREST1 = ...
        double(BiasREST2MinusREST1);
end