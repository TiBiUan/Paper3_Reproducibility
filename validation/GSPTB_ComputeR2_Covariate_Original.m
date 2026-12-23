function R2 = GSPTB_ComputeR2_Covariate_Original( ...
    y_fit,y,cova)
% GSPTB_ComputeR2_Covariate_Original - Original
% covariate-adjusted coefficient of determination
% implementation used in Paper 3.
%
% Notes:
%   The original computational implementation is retained
%   unchanged for numerical validation purposes.
%
% Dependencies:
%   y_regress_ss

    [~,res_fit] = y_regress_ss(y_fit,cova);

    [~,res] = y_regress_ss(y,cova);

    R2 = 1 - sum((res_fit-res).^2)/ ...
        sum((mean(res)-res).^2);
end