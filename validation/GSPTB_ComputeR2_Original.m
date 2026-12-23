function R2 = GSPTB_ComputeR2_Original(y_fit,y_actual)
% GSPTB_ComputeR2_Original - Original coefficient of
% determination implementation used in Paper 3.
%
% Syntax:
%   R2 = GSPTB_ComputeR2_Original(y_fit,y_actual)
%
% Notes:
%   The original computational implementation is retained
%   unchanged for numerical validation purposes.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.

    R2 = 1 - sum((y_fit-y_actual).^2)/ ...
        sum((mean(y_actual)-y_actual).^2);
end