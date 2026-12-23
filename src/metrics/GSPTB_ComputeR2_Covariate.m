function R2 = GSPTB_ComputeR2_Covariate( ...
    y_fit,y,cova,IncludeIntercept)
% GSPTB_ComputeR2_Covariate - Compute the coefficient of
% determination after covariate residualization.
%
% Syntax:
%   R2 = GSPTB_ComputeR2_Covariate(y_fit,y,cova)
%
%   R2 = GSPTB_ComputeR2_Covariate( ...
%       y_fit,y,cova,IncludeIntercept)
%
% Description:
%   Separately residualizes predicted and observed values
%   with respect to a common covariate design matrix,
%   then computes the coefficient of determination
%   between the resulting residual vectors.
%
% Inputs:
%   y_fit            - Vector of predicted or fitted
%                      values.
%
%   y                - Vector of observed values.
%
%                      Both vectors must be real, finite,
%                      single or double precision, with
%                      equal lengths and at least two
%                      observations.
%
%   cova             - N-by-P covariate matrix, where N
%                      is the number of observations and
%                      P is the number of covariates.
%                      Real, finite, single or double
%                      precision.
%
%   IncludeIntercept - Logical scalar specifying whether
%                      an intercept should be added to
%                      the covariate design matrix.
%
%                      false: Use the supplied design
%                             matrix unchanged.
%
%                      true:  Prepend a column of ones.
%
%                      Default: false.
%
% Outputs:
%   R2               - Scalar covariate-adjusted
%                      coefficient of determination,
%                      returned in double precision.
%
%                      NaN is returned when the observed
%                      residuals have zero variance.
%
% Notes:
%   - The default behavior preserves the historical
%     Paper 3 residualization convention.
%   - No intercept is automatically introduced unless
%     IncludeIntercept is true.
%   - An intercept may already be present in the supplied
%     covariate design matrix.
%   - Predicted and observed values are residualized
%     separately using the same design matrix.
%   - Intercept inclusion removes the respective means
%     of predicted and observed values, up to numerical
%     precision.
%   - This function adjusts the evaluation metric and
%     does not modify the fitted predictive model.
%   - All computations are performed in double precision.
%   - No variance threshold or denominator regularization
%     is introduced.
%
% Dependencies:
%   y_regress_ss
%
% See also:
%   GSPTB_ComputeR2



    %% 1. Default parameters

    if nargin < 4

        IncludeIntercept = false;
    end



    %% 2. Input validation

    validateattributes(y_fit,{'single','double'}, ...
        {'vector','nonempty','real','finite'}, ...
        mfilename,'y_fit');

    validateattributes(y,{'single','double'}, ...
        {'vector','nonempty','real','finite'}, ...
        mfilename,'y');

    validateattributes(cova,{'single','double'}, ...
        {'2d','nonempty','real','finite'}, ...
        mfilename,'cova');

    validateattributes(IncludeIntercept,{'logical'}, ...
        {'scalar'},mfilename,'IncludeIntercept');

    assert(numel(y_fit) == numel(y), ...
        'Predicted and observed vectors must have equal lengths.');

    N = numel(y);

    assert(N >= 2, ...
        'At least two observations are required.');

    assert(size(cova,1) == N, ...
        'Covariate rows must match the number of observations.');



    %% 3. Numerical precision and orientation

    y_fit = double(y_fit(:));

    y = double(y(:));

    X = double(cova);



    %% 4. Covariate design matrix

    if IncludeIntercept

        X = [ones(N,1),X];
    end



    %% 5. Covariate residualization

    [~,res_fit] = y_regress_ss(y_fit,X);

    [~,res] = y_regress_ss(y,X);

    assert(all(isfinite(res_fit)) && all(isfinite(res)), ...
        'Covariate residualization produced nonfinite values.');



    %% 6. Coefficient of determination

    if all(res == res(1))

        R2 = NaN;

        return;
    end

    % Preserve the historical sum-of-squares convention.
    SS_res = sum((res_fit-res).^2);

    SS_tot = sum((mean(res)-res).^2);

    if SS_tot == 0

        R2 = NaN;

        return;
    end

    R2 = 1 - SS_res/SS_tot;
end