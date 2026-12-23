function [F,C,RegionalVariance,RegionalEnergy] = ...
    GSPTB_ComputeRegionalFeatures_Original(XFiltered)

    F = corr(XFiltered);
    C = cov(XFiltered);

    ZeroVar = std(XFiltered,0,1) < eps;

    F(ZeroVar,:) = 0;
    F(:,ZeroVar) = 0;
    C(ZeroVar,:) = 0;
    C(:,ZeroVar) = 0;

    assert(all(isfinite(F(:))) && all(isfinite(C(:))), ...
        'Invalid FC/covariance.');

    RegionalVariance = diag(C)';

    RegionalEnergy = mean(XFiltered.^2,1);
end