function R2 = GSPTB_ComputeR2_Covariate_WithInt_Original( ...
    y_fit,y,cova)
% GSPTB_ComputeR2_Covariate_WithInt_Original - Historical
% intercept-inclusive covariate-adjusted coefficient
% of determination implementation.
%
% Notes:
%   The original computational implementation is retained
%   unchanged for numerical validation purposes.
%
% Dependencies:
%   y_regress_ss

    X = [ones(size(cova,1),1),cova];

    [~,res_fit] = y_regress_ss(y_fit,X);

    [~,res] = y_regress_ss(y,X);

    R2 = 1 - sum((res_fit-res).^2) / ...
        sum((res-mean(res)).^2);
end