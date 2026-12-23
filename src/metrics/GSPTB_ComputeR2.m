function R2 = GSPTB_ComputeR2(y_fit,y_actual)
% GSPTB_ComputeR2 - Compute the coefficient of determination
% between predicted and observed values.
%
% Syntax:
%   R2 = GSPTB_ComputeR2(y_fit,y_actual)
%
% Description:
%   Computes the coefficient of determination as one minus
%   the ratio between the residual sum of squares and the
%   total sum of squares of the observed values:
%
%       R2 = 1 - SS_res / SS_tot
%
%   The reference prediction is the mean of the observed
%   values within the evaluation sample.
%
% Inputs:
%   y_fit    - Vector of predicted or fitted values.
%              Real, finite, single or double precision.
%
%   y_actual - Vector of observed values.
%              Real, finite, single or double precision.
%
%              Both vectors must contain the same number
%              of elements, with at least two observations.
%              Row and column vectors are supported.
%
% Outputs:
%   R2       - Scalar coefficient of determination,
%              returned in double precision.
%
%              NaN is returned when the observed values
%              are constant.
%
% Notes:
%   - The coefficient of determination is bounded above
%     by one but is not bounded below.
%   - Negative values indicate worse predictive performance
%     than the mean of the observed values.
%   - This metric is not equivalent to squared Pearson
%     correlation between predicted and observed values.
%   - No centering, standardization or covariate regression
%     is applied to the input vectors.
%   - All computations are performed in double precision.
%   - No variance threshold or denominator regularization
%     is introduced.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.
%
% See also:
%   GSPTB_ComputeR2_Covariate



    %% 1. Input validation

    validateattributes(y_fit,{'single','double'}, ...
        {'vector','nonempty','real','finite'}, ...
        mfilename,'y_fit');

    validateattributes(y_actual,{'single','double'}, ...
        {'vector','nonempty','real','finite'}, ...
        mfilename,'y_actual');

    assert(numel(y_fit) == numel(y_actual), ...
        'Predicted and observed vectors must have equal lengths.');

    assert(numel(y_actual) >= 2, ...
        'At least two observations are required.');



    %% 2. Numerical precision and orientation

    y_fit = double(y_fit(:));

    y_actual = double(y_actual(:));



    %% 3. Coefficient of determination

    % Constant observed values yield an undefined R2.
    if all(y_actual == y_actual(1))

        R2 = NaN;

        return;
    end

    % Preserve the original sum-of-squares convention.
    SS_res = sum((y_fit-y_actual).^2);

    SS_tot = sum((mean(y_actual)-y_actual).^2);

    R2 = 1 - SS_res/SS_tot;
end